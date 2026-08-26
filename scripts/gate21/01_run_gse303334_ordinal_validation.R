#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(digest)
  library(jsonlite)
  library(sandwich)
  library(lmtest)
  library(metafor)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(210303334)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results/gate21")
fig_dir <- file.path(root, "figures/gate21")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

expr_file <- file.path(res_dir, "gate21_gse303334_log2cpm_gene_matrix.tsv.gz")
sample_file <- file.path(root, "config/gate21_sample_lock.tsv")
p7_file <- file.path(root, "results/gate3/gse184118_cnmf_program_top_genes.tsv")
gate17_effect_file <- file.path(root, "results/gate17/gate17_cohort_hedges_g.tsv")
lock_file <- file.path(root, "config/gate21_gse303334_lock.tsv")
figure_lock_file <- file.path(root, "config/gate21_figure_contract.tsv")
prereg_file <- file.path(root, "reports/62_gate21_gse303334_preregistration.md")
asset_status_file <- file.path(res_dir, "gate21_asset_status.txt")
inputs <- c(expr_file, sample_file, p7_file, gate17_effect_file, lock_file,
            figure_lock_file, prereg_file, asset_status_file)
stopifnot(all(file.exists(inputs)))
stopifnot(trimws(readLines(asset_status_file, warn = FALSE)[1]) == "PASS_ASSET_READY_FOR_FROZEN_ANALYSIS")

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
p7_tab <- read.delim(p7_file, check.names = FALSE)
p7_top30 <- p7_tab$gene[p7_tab$program == "P7" & p7_tab$rank <= 30]
stopifnot(length(p7_top30) == 30L, length(unique(p7_top30)) == 30L)

expr_tab <- read.delim(gzfile(expr_file), check.names = FALSE)
rownames(expr_tab) <- expr_tab$gene_symbol
expr <- as.matrix(expr_tab[, setdiff(names(expr_tab), "gene_symbol"), drop = FALSE])
storage.mode(expr) <- "double"
meta <- read.delim(sample_file, check.names = FALSE, na.strings = c("NA", ""))
stopifnot(nrow(meta) == 29L, all(meta$sample_id %in% colnames(expr)),
          all(core12 %in% rownames(expr)), all(p7_top30 %in% rownames(expr)))
meta$primary_ordinal <- as.logical(meta$primary_ordinal)
meta$grade_numeric <- as.numeric(meta$grade_numeric)
meta$idh_mutant <- ifelse(meta$idh_status == "WT", 0,
                          ifelse(is.na(meta$idh_status), NA, 1))
primary <- meta[meta$primary_ordinal, ]
stopifnot(nrow(primary) == 22L,
          identical(as.integer(table(factor(primary$grade_label, levels = c("G1", "G2", "G3")))), c(6L, 14L, 2L)))

all_genes <- unique(c(core12, p7_top30))
primary_expr <- expr[all_genes, primary$sample_id, drop = FALSE]
gene_mean <- rowMeans(primary_expr)
gene_sd <- apply(primary_expr, 1, sd)
stopifnot(all(is.finite(gene_sd)), all(gene_sd > 0))
z_all <- sweep(expr[all_genes, meta$sample_id, drop = FALSE], 1, gene_mean, "-")
z_all <- sweep(z_all, 1, gene_sd, "/")

score_set <- function(genes) colMeans(z_all[genes, , drop = FALSE])
scores <- data.frame(
  sample_id = meta$sample_id,
  core12_score = score_set(core12)[meta$sample_id],
  P7_top30_score = score_set(p7_top30)[meta$sample_id],
  stringsAsFactors = FALSE
)
scores <- merge(meta, scores, by = "sample_id", sort = FALSE)
scores <- scores[match(meta$sample_id, scores$sample_id), ]
stopifnot(all(scores$sample_id == meta$sample_id))
write.table(scores, file.path(res_dir, "gate21_patient_program_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ordinal <- scores[scores$primary_ordinal, ]
tau_b <- function(x, grade) suppressWarnings(cor(x, grade, method = "kendall", use = "complete.obs"))
grade_groups <- split(seq_len(nrow(ordinal)), ordinal$grade_label)

perm_test <- function(x, grade, B = 100000L) {
  obs <- tau_b(x, grade)
  vals <- numeric(B)
  for (b in seq_len(B)) vals[b] <- tau_b(x, sample(grade, replace = FALSE))
  p <- (1 + sum(vals >= obs - 1e-15)) / (B + 1)
  list(tau = obs, p_one_sided = p, permutations = B)
}

strat_boot <- function(x, grade_label, grade_numeric, B = 10000L) {
  groups <- split(seq_along(x), grade_label)
  vals <- numeric(B)
  for (b in seq_len(B)) {
    idx <- unlist(lapply(groups, function(ii) sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
    vals[b] <- tau_b(x[idx], grade_numeric[idx])
  }
  c(low = unname(quantile(vals, 0.025, na.rm = TRUE, type = 7)),
    high = unname(quantile(vals, 0.975, na.rm = TRUE, type = 7)))
}

primary_rows <- lapply(c("core12_score", "P7_top30_score"), function(feature) {
  pt <- perm_test(ordinal[[feature]], ordinal$grade_numeric)
  ci <- strat_boot(ordinal[[feature]], ordinal$grade_label, ordinal$grade_numeric)
  data.frame(feature = feature, n = nrow(ordinal), kendall_tau_b = pt$tau,
             ci_low = ci["low"], ci_high = ci["high"],
             permutation_p_one_sided = pt$p_one_sided,
             permutations = pt$permutations, bootstraps = 10000L,
             endpoint_role = ifelse(feature == "core12_score", "primary", "key_secondary"))
})
primary_tests <- do.call(rbind, primary_rows)
primary_tests$pass <- with(primary_tests, kendall_tau_b > 0 & permutation_p_one_sided < 0.05)
write.table(primary_tests, file.path(res_dir, "gate21_ordinal_primary_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

individual_genes <- unique(c(core12, p7_top30))
gene_rows <- lapply(individual_genes, function(g) {
  x <- as.numeric(expr[g, ordinal$sample_id])
  ct <- suppressWarnings(cor.test(x, ordinal$grade_numeric, method = "kendall", exact = FALSE,
                                  alternative = "greater"))
  ci <- strat_boot(x, ordinal$grade_label, ordinal$grade_numeric)
  data.frame(gene = g, in_core12 = g %in% core12, in_P7_top30 = g %in% p7_top30,
             n = length(x), kendall_tau_b = tau_b(x, ordinal$grade_numeric),
             ci_low = ci["low"], ci_high = ci["high"], p_one_sided = ct$p.value)
})
gene_tests <- do.call(rbind, gene_rows)
gene_tests$core12_bh <- NA_real_
gene_tests$p7_bh <- NA_real_
gene_tests$core12_bh[gene_tests$in_core12] <- p.adjust(gene_tests$p_one_sided[gene_tests$in_core12], method = "BH")
gene_tests$p7_bh[gene_tests$in_P7_top30] <- p.adjust(gene_tests$p_one_sided[gene_tests$in_P7_top30], method = "BH")
write.table(gene_tests, file.path(res_dir, "gate21_individual_gene_trend_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

robust_model <- function(feature) {
  d <- ordinal[, c(feature, "grade_numeric", "idh_mutant")]
  names(d)[1] <- "score"
  d$score <- as.numeric(scale(d$score))
  fit <- lm(score ~ grade_numeric + idh_mutant, data = d)
  vc <- vcovHC(fit, type = "HC3")
  co <- coeftest(fit, vcov. = vc)
  est <- co["grade_numeric", "Estimate"]
  se <- co["grade_numeric", "Std. Error"]
  data.frame(feature = feature, n = nrow(d), grade_beta_per_level = est, hc3_se = se,
             ci_low = est - qnorm(0.975) * se, ci_high = est + qnorm(0.975) * se,
             p_two_sided = co["grade_numeric", "Pr(>|t|)"],
             idh_beta = co["idh_mutant", "Estimate"],
             idh_hc3_se = co["idh_mutant", "Std. Error"],
             idh_p_two_sided = co["idh_mutant", "Pr(>|t|)"],
             adjusted_for = "binary IDH mutant vs WT")
}
idh_models <- do.call(rbind, lapply(c("core12_score", "P7_top30_score"), robust_model))
write.table(idh_models, file.path(res_dir, "gate21_idh_adjusted_grade_models.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

hedges_g <- function(x_low, x_high) {
  n1 <- length(x_low); n2 <- length(x_high); df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * var(x_low) + (n2 - 1) * var(x_high)) / df)
  d <- (mean(x_high) - mean(x_low)) / sp
  J <- 1 - 3 / (4 * df - 1)
  g <- J * d
  v <- (n1 + n2) / (n1 * n2) + g^2 / (2 * df)
  c(g = g, variance = v, se = sqrt(v), ci_low = g - 1.96 * sqrt(v), ci_high = g + 1.96 * sqrt(v))
}

cliff_delta <- function(x_low, x_high) {
  mean(outer(x_high, x_low, FUN = function(a, b) sign(a - b)))
}

pairwise_rows <- list()
for (feature in c("core12_score", "P7_top30_score")) {
  for (contrast in c("G1_vs_G2", "G2_vs_G3")) {
    lev <- strsplit(contrast, "_vs_")[[1]]
    x_low <- ordinal[[feature]][ordinal$grade_label == lev[1]]
    x_high <- ordinal[[feature]][ordinal$grade_label == lev[2]]
    hg <- hedges_g(x_low, x_high)
    wt <- suppressWarnings(wilcox.test(x_high, x_low, alternative = "greater", exact = TRUE))
    pairwise_rows[[length(pairwise_rows) + 1L]] <- data.frame(
      feature = feature, contrast = contrast, n_low = length(x_low), n_high = length(x_high),
      median_low = median(x_low), median_high = median(x_high), hedges_g = hg["g"],
      variance = hg["variance"], ci_low = hg["ci_low"], ci_high = hg["ci_high"],
      cliff_delta_high_minus_low = cliff_delta(x_low, x_high),
      mann_whitney_p_one_sided = wt$p.value
    )
  }
}
pairwise <- do.call(rbind, pairwise_rows)
write.table(pairwise, file.path(res_dir, "gate21_pairwise_grade_sensitivities.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

idh_direction <- do.call(rbind, lapply(c("core12_score", "P7_top30_score"), function(feature) {
  do.call(rbind, lapply(c("G1", "G2", "G3"), function(gr) {
    d <- ordinal[ordinal$grade_label == gr, ]
    data.frame(feature = feature, grade = gr,
               n_mutant = sum(d$idh_mutant == 1), n_wt = sum(d$idh_mutant == 0),
               median_mutant = if (sum(d$idh_mutant == 1) > 0) median(d[[feature]][d$idh_mutant == 1]) else NA,
               median_wt = if (sum(d$idh_mutant == 0) > 0) median(d[[feature]][d$idh_mutant == 0]) else NA,
               mutant_minus_wt = if (all(c(0, 1) %in% d$idh_mutant)) median(d[[feature]][d$idh_mutant == 1]) - median(d[[feature]][d$idh_mutant == 0]) else NA)
  }))
}))
write.table(idh_direction, file.path(res_dir, "gate21_idh_stratified_direction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gate17 <- read.delim(gate17_effect_file, check.names = FALSE)
meta_rows <- list()
meta_source <- list()
for (feature in c("core12_score", "P7_top30_score")) {
  old <- gate17[gate17$feature == feature, c("cohort", "hedges_g", "variance", "ci_low", "ci_high")]
  new <- pairwise[pairwise$feature == feature & pairwise$contrast == "G2_vs_G3",
                  c("hedges_g", "variance", "ci_low", "ci_high")]
  new$cohort <- "GSE303334"
  new <- new[, names(old)]
  src <- rbind(old, new)
  src$feature <- feature
  src$row_type <- "study"
  fit <- rma.uni(yi = src$hedges_g, vi = src$variance, method = "REML", test = "knha")
  pooled <- data.frame(cohort = "REML (HK)", hedges_g = as.numeric(fit$b), variance = NA_real_,
                       ci_low = fit$ci.lb, ci_high = fit$ci.ub, feature = feature, row_type = "pooled")
  meta_source[[feature]] <- rbind(src, pooled)
  meta_rows[[feature]] <- data.frame(feature = feature, k = fit$k, reml = as.numeric(fit$b),
                                     se_hk = fit$se, ci_low_hk = fit$ci.lb, ci_high_hk = fit$ci.ub,
                                     p_hk = fit$pval, tau2 = fit$tau2, I2_percent = fit$I2,
                                     all_study_effects_positive = all(src$hedges_g > 0),
                                     hk_excludes_zero = fit$ci.lb > 0 | fit$ci.ub < 0)
}
meta_source <- do.call(rbind, meta_source)
meta_results <- do.call(rbind, meta_rows)
write.table(meta_source, file.path(res_dir, "gate21_three_study_meta_forest_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(meta_results, file.path(res_dir, "gate21_three_study_meta_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Figure 1: Wang 2026 Fig.2E heatmap grammar, Xu 2026 Fig.5A colors.
group_levels <- c("Enchondroma", "G1", "G2", "G3", "DDCS")
scores$plot_group <- factor(ifelse(scores$grade_label == "Enchondroma", "Enchondroma",
                                   ifelse(scores$grade_label == "DDCS", "DDCS", scores$grade_label)),
                            levels = group_levels)
sample_order <- scores$sample_id[order(scores$plot_group, scores$patient_label)]
heat_genes <- unique(c(core12, p7_top30))
heat <- as.data.frame(as.table(z_all[heat_genes, sample_order, drop = FALSE]))
names(heat) <- c("gene", "sample_id", "z")
heat$gene <- factor(heat$gene, levels = rev(heat_genes))
heat$sample_id <- factor(heat$sample_id, levels = sample_order)
heat <- merge(heat, scores[, c("sample_id", "plot_group")], by = "sample_id", sort = FALSE)
heat$sample_id <- factor(heat$sample_id, levels = sample_order)
p1 <- ggplot(heat, aes(sample_id, gene, fill = pmax(pmin(z, 2.5), -2.5))) +
  geom_tile(color = "#FFFFFF", linewidth = 0.12) +
  facet_grid(. ~ plot_group, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2C7FB8", mid = "#F7F7F7", high = "#D6604D", midpoint = 0,
                       limits = c(-2.5, 2.5), name = "Gene z") +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 7.5) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line = element_blank(),
        panel.spacing.x = unit(0.8, "mm"), strip.background = element_blank(),
        strip.text = element_text(size = 7.5, face = "bold"), legend.position = "right")

# Figure 2: Wang 2026 Fig.2D violin-box grammar.
long_scores <- rbind(
  data.frame(sample_id = scores$sample_id, plot_group = scores$plot_group, program = "Core12", score = scores$core12_score),
  data.frame(sample_id = scores$sample_id, plot_group = scores$plot_group, program = "P7 top30", score = scores$P7_top30_score)
)
pal <- c(Enchondroma = "#D3D3D3", G1 = "#4E9AC6", G2 = "#B8B8B8", G3 = "#D6604D", DDCS = "#A63C1C")
subtitle_text <- sprintf("Frozen ordinal tests: core12 tau=%.3f, P=%.4g; P7 tau=%.3f, P=%.4g",
                         primary_tests$kendall_tau_b[primary_tests$feature == "core12_score"],
                         primary_tests$permutation_p_one_sided[primary_tests$feature == "core12_score"],
                         primary_tests$kendall_tau_b[primary_tests$feature == "P7_top30_score"],
                         primary_tests$permutation_p_one_sided[primary_tests$feature == "P7_top30_score"])
p2 <- ggplot(long_scores, aes(plot_group, score, fill = plot_group)) +
  geom_violin(scale = "width", trim = TRUE, color = "#231F20", linewidth = 0.25, alpha = 0.75) +
  geom_boxplot(width = 0.18, outlier.shape = NA, color = "#231F20", fill = "#FFFFFF", linewidth = 0.35) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 210303334),
             shape = 21, size = 1.4, stroke = 0.25, color = "#231F20") +
  facet_wrap(~ program, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = pal, drop = FALSE) +
  labs(x = NULL, y = "Frozen program score", subtitle = subtitle_text) +
  theme_classic(base_size = 8) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        plot.subtitle = element_text(size = 6.8))

# Figure 3: Wang 2026 Fig.2I / Cochrane forest grammar.
forest3 <- rbind(
  data.frame(label = c("Core12 score", "P7 top30 score"),
             effect = primary_tests$kendall_tau_b, ci_low = primary_tests$ci_low, ci_high = primary_tests$ci_high,
             category = "Program"),
  data.frame(label = core12,
             effect = gene_tests$kendall_tau_b[match(core12, gene_tests$gene)],
             ci_low = gene_tests$ci_low[match(core12, gene_tests$gene)],
             ci_high = gene_tests$ci_high[match(core12, gene_tests$gene)], category = "Core gene")
)
forest3$label <- factor(forest3$label, levels = rev(forest3$label))
write.table(forest3, file.path(res_dir, "gate21_ordinal_forest_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p3 <- ggplot(forest3, aes(effect, label)) +
  geom_vline(xintercept = 0, color = "#808080", linetype = 2, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, color = "#231F20", linewidth = 0.4) +
  geom_point(shape = 15, color = "#333399", size = 2.2) +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  labs(x = "Kendall tau-b with ordinal grade (95% bootstrap CI)", y = NULL) +
  theme_classic(base_size = 8) + theme(panel.grid.major.y = element_blank())

# Figure 4: exact Gate17/Cochrane study and pooled grammar.
meta_source$feature_label <- ifelse(meta_source$feature == "core12_score", "Core12 score", "P7 top30 score")
meta_source$cohort <- factor(meta_source$cohort, levels = c("REML (HK)", "GSE303334", "GSE299759", "E-MTAB-7264"))
p4 <- ggplot(meta_source, aes(hedges_g, cohort)) +
  geom_vline(xintercept = 0, color = "#808080", linetype = 2, linewidth = 0.35) +
  geom_errorbarh(data = subset(meta_source, row_type == "study"), aes(xmin = ci_low, xmax = ci_high),
                 height = 0, color = "#231F20", linewidth = 0.4) +
  geom_point(data = subset(meta_source, row_type == "study"), shape = 15, color = "#333399", size = 2.2) +
  geom_errorbarh(data = subset(meta_source, row_type == "pooled"), aes(xmin = ci_low, xmax = ci_high),
                 height = 0, color = "#333399", linewidth = 0.75) +
  geom_point(data = subset(meta_source, row_type == "pooled"), shape = 23, fill = "#333399", color = "#333399", size = 3) +
  facet_wrap(~ feature_label, nrow = 1, scales = "free_x") +
  labs(x = "Hedges g (G3 minus G2)", y = NULL) + theme_bw(base_size = 8) +
  theme(strip.background = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

save_pair <- function(plot, stem, width_mm, height_mm) {
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot, width = width_mm, height = height_mm,
         units = "mm", device = cairo_pdf, bg = "white")
  grDevices::png(file.path(fig_dir, paste0(stem, ".png")),
                 width = width_mm / 25.4, height = height_mm / 25.4,
                 units = "in", res = 600, type = "cairo", bg = "white")
  print(plot)
  grDevices::dev.off()
}
save_pair(p1, "G21_F01_patient_feature_heatmap", 170, 145)
save_pair(p2, "G21_F02_program_violin_box", 170, 95)
save_pair(p3, "G21_F03_ordinal_effect_forest", 105, 125)
save_pair(p4, "G21_F04_three_study_meta_forest", 170, 88)

fig_manifest <- data.frame(
  figure_id = rep(c("G21_F01", "G21_F02", "G21_F03", "G21_F04"), each = 2),
  file = c("G21_F01_patient_feature_heatmap.pdf", "G21_F01_patient_feature_heatmap.png",
           "G21_F02_program_violin_box.pdf", "G21_F02_program_violin_box.png",
           "G21_F03_ordinal_effect_forest.pdf", "G21_F03_ordinal_effect_forest.png",
           "G21_F04_three_study_meta_forest.pdf", "G21_F04_three_study_meta_forest.png"),
  published_prototype = rep(c("Wang 2026 Fig.2E + Xu 2026 Fig.5A colors",
                              "Wang 2026 Fig.2D violin-box",
                              "Wang 2026 Fig.2I + Cochrane forest",
                              "Cochrane Review Manager forest"), each = 2),
  palette_source = rep(c("config/gate8_published_palette.tsv", "config/gate8_published_palette.tsv",
                         "config/gate17_published_palette.tsv", "config/gate17_published_palette.tsv"), each = 2),
  source_table = rep(c("results/gate21/gate21_patient_program_scores.tsv + gene matrix",
                       "results/gate21/gate21_patient_program_scores.tsv",
                       "results/gate21/gate21_ordinal_forest_source.tsv",
                       "results/gate21/gate21_three_study_meta_forest_source.tsv"), each = 2),
  width_mm = rep(c(170, 170, 105, 170), each = 2),
  height_mm = rep(c(145, 95, 125, 88), each = 2),
  status = "GENERATED_BY_PREREGISTERED_CONTRACT"
)
fig_manifest$bytes <- file.info(file.path(fig_dir, fig_manifest$file))$size
fig_manifest$sha256 <- vapply(file.path(fig_dir, fig_manifest$file), digest, character(1), algo = "sha256", file = TRUE)
write.table(fig_manifest, file.path(res_dir, "gate21_figure_provenance_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

primary_core <- primary_tests[primary_tests$feature == "core12_score", ]
status <- if (primary_core$pass) "PASS_PRIMARY_ORDINAL_TREND" else "COMPLETE_PRIMARY_ORDINAL_TREND_NOT_SUPPORTED"
summary_tab <- data.frame(
  item = c("gate_status", "released_samples", "primary_G1", "primary_G2", "primary_G3", "context_enchondroma", "context_DDCS",
           "core12_coverage", "P7_top30_coverage", "primary_core12_tau", "primary_core12_permutation_p",
           "key_secondary_P7_tau", "key_secondary_P7_permutation_p", "core12_primary_pass",
           "GSE303334_core12_G2_G3_hedges_g", "three_study_core12_REML", "three_study_core12_HK_low", "three_study_core12_HK_high"),
  value = c(status, nrow(scores), sum(ordinal$grade_label == "G1"), sum(ordinal$grade_label == "G2"), sum(ordinal$grade_label == "G3"),
            sum(scores$grade_label == "Enchondroma"), sum(scores$grade_label == "DDCS"), "12/12", "30/30",
            primary_core$kendall_tau_b, primary_core$permutation_p_one_sided,
            primary_tests$kendall_tau_b[primary_tests$feature == "P7_top30_score"],
            primary_tests$permutation_p_one_sided[primary_tests$feature == "P7_top30_score"],
            primary_core$pass,
            pairwise$hedges_g[pairwise$feature == "core12_score" & pairwise$contrast == "G2_vs_G3"],
            meta_results$reml[meta_results$feature == "core12_score"],
            meta_results$ci_low_hk[meta_results$feature == "core12_score"],
            meta_results$ci_high_hk[meta_results$feature == "core12_score"])
)
write.table(summary_tab, file.path(res_dir, "gate21_gate_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(status, file.path(res_dir, "gate21_status.txt"))

fingerprints <- data.frame(file = inputs, bytes = file.info(inputs)$size,
                           sha256 = vapply(inputs, digest, character(1), algo = "sha256", file = TRUE))
fingerprints$file <- sub(paste0("^", root, "/"), "", fingerprints$file)
write.table(fingerprints, file.path(res_dir, "gate21_analysis_input_fingerprints.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
env <- list(timestamp_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), R = R.version.string,
            seed = 210303334L, permutations = 100000L, bootstraps = 10000L,
            packages = list(ggplot2 = as.character(packageVersion("ggplot2")),
                            sandwich = as.character(packageVersion("sandwich")),
                            lmtest = as.character(packageVersion("lmtest")),
                            metafor = as.character(packageVersion("metafor"))))
write_json(env, file.path(res_dir, "gate21_analysis_environment.json"), pretty = TRUE, auto_unbox = TRUE)
cat(status, "\n")
