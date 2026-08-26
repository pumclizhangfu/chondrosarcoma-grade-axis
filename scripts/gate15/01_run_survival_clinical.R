#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(survival)
  library(ggplot2)
  library(gridExtra)
  library(grid)
  library(patchwork)
  library(digest)
  library(jsonlite)
})

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(150019)

project_root <- normalizePath(".", mustWork = TRUE)
result_dir <- file.path(project_root, "results", "gate15")
figure_dir <- file.path(project_root, "figures", "gate15")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

supplement_file <- file.path(project_root, "data", "reference", "published_source", "Nicolle2019_Supplementary_Data_1.xlsx")
expression_file <- file.path(project_root, "results", "gate4", "emtab7264_rma_unambiguous_gene_matrix.tsv.gz")
lock_file <- file.path(project_root, "config", "gate15_survival_clinical_lock.tsv")
palette_file <- file.path(project_root, "config", "gate15_published_palette.tsv")
figure_contract_file <- file.path(project_root, "config", "gate15_19_figure_contract.tsv")

required_inputs <- c(supplement_file, expression_file, lock_file, palette_file, figure_contract_file)
stopifnot(all(file.exists(required_inputs)))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")

palette <- c(
  low = "#1F78B4", high = "#E31A1C", lightblue = "#A6CEE3",
  magenta = "#CB4BDA", green = "#B2DF8A", gold = "#E6AB02",
  idh = "#238B45", col2a1 = "#6A51A3", cdkn2a = "#80B1D3",
  tp53 = "#FB8072", missing = "#BEBEBE", altrow = "#EDEDED",
  ink = "#000000", paper = "#FFFFFF"
)

save_png <- function(filename, plot_object, width, height, is_grob = FALSE) {
  grDevices::png(filename, width = width, height = height, units = "in", res = 300, type = "cairo")
  if (is_grob) {
    grid.newpage()
    grid.draw(plot_object)
  } else {
    print(plot_object)
  }
  grDevices::dev.off()
}

# readxl cannot reliably unzip a workbook from a non-ASCII absolute path in the
# system R locale, so copy the immutable source workbook to an ASCII tempfile.
tmp_xlsx <- tempfile(pattern = "gate15_nicolle_", fileext = ".xlsx")
stopifnot(file.copy(supplement_file, tmp_xlsx, overwrite = TRUE))
clinical <- as.data.frame(read_excel(tmp_xlsx, sheet = "MOMsamples"))
unlink(tmp_xlsx)

expr <- read.delim(gzfile(expression_file), check.names = FALSE)
stopifnot(identical(expr$gene_symbol, unique(expr$gene_symbol)))
stopifnot(all(core12 %in% expr$gene_symbol))
rownames(expr) <- expr$gene_symbol

g23 <- clinical[clinical$Histology %in% c("G2", "G3"), , drop = FALSE]
stopifnot(nrow(g23) == 56L)
stopifnot(all(g23$sampleID %in% colnames(expr)))

core_matrix <- as.matrix(expr[core12, g23$sampleID, drop = FALSE])
storage.mode(core_matrix) <- "double"
core_z_56 <- t(scale(t(core_matrix), center = TRUE, scale = TRUE))
stopifnot(!anyNA(core_z_56))
core_score_56 <- colMeans(core_z_56)
frozen_median <- unname(median(core_score_56))

g23$core12_score <- core_score_56[match(g23$sampleID, names(core_score_56))]
g23$core12_group <- ifelse(g23$core12_score > frozen_median, "High", "Low")
for (gene in core12) {
  g23[[paste0(gene, "_z56")]] <- core_z_56[gene, match(g23$sampleID, colnames(core_z_56))]
}

# Explicit source-table labels distinguish wild type from missing values.
g23$IDH_status <- ifelse(
  is.na(g23$IDH1.AAmut) & is.na(g23$IDH2.AAmut), NA_character_,
  ifelse((!is.na(g23$IDH1.AAmut) & g23$IDH1.AAmut != "wt") |
           (!is.na(g23$IDH2.AAmut) & g23$IDH2.AAmut != "wt"), "mut", "wt")
)
g23$COL2A1_status <- ifelse(is.na(g23$COL2A1), NA_character_, ifelse(g23$COL2A1 == "wt", "wt", "mut"))
g23$TP53_status <- ifelse(is.na(g23$TP53), NA_character_, ifelse(g23$TP53 == "wt", "wt", "mut"))
g23$CDKN2A_status <- ifelse(is.na(g23$CDKN2A.CN), NA_character_, ifelse(g23$CDKN2A.CN < 0, "loss", "nonloss"))

analysis <- g23[!is.na(g23$OS.delay) & !is.na(g23$OS.event), , drop = FALSE]
stopifnot(nrow(analysis) == 49L, sum(analysis$OS.event) == 12L)
analysis$core12_sd <- as.numeric(scale(analysis$core12_score))
for (gene in core12) {
  analysis[[paste0(gene, "_sd")]] <- as.numeric(scale(analysis[[paste0(gene, "_z56")]]))
}
analysis$grade_factor <- factor(analysis$Histology, levels = c("G2", "G3"))
analysis$score_group <- factor(analysis$core12_group, levels = c("Low", "High"))
analysis$IDH_factor <- factor(analysis$IDH_status, levels = c("wt", "mut"))
analysis$COL2A1_factor <- factor(analysis$COL2A1_status, levels = c("wt", "mut"))
analysis$TP53_factor <- factor(analysis$TP53_status, levels = c("wt", "mut"))
analysis$CDKN2A_factor <- factor(analysis$CDKN2A_status, levels = c("nonloss", "loss"))

write.table(
  analysis[, c("sampleID", "PatientID", "Histology", "OS.delay", "OS.event",
               "core12_score", "core12_sd", "score_group", "IDH_status",
               "COL2A1_status", "TP53_status", "CDKN2A.CN", "CDKN2A_status")],
  gzfile(file.path(result_dir, "gate15_analysis_population.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  data.frame(metric = c("g23_expression_n", "survival_complete_n", "death_events",
                        "g2_n", "g2_events", "g3_n", "g3_events",
                        "frozen_score_median_56", "minimum_os_months", "maximum_os_months"),
             value = c(nrow(g23), nrow(analysis), sum(analysis$OS.event),
                       sum(analysis$Histology == "G2"), sum(analysis$OS.event[analysis$Histology == "G2"]),
                       sum(analysis$Histology == "G3"), sum(analysis$OS.event[analysis$Histology == "G3"]),
                       frozen_median, min(analysis$OS.delay), max(analysis$OS.delay))),
  file.path(result_dir, "gate15_population_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)

fit_cox <- function(data, variable, variable_id, family, comparison) {
  use <- data[, c("OS.delay", "OS.event", variable), drop = FALSE]
  names(use)[3] <- "x"
  use <- use[complete.cases(use), , drop = FALSE]
  if (nrow(use) == 0L || sum(use$OS.event) < 2L || length(unique(use$x)) < 2L) {
    return(list(
      result = data.frame(family = family, variable = variable_id, comparison = comparison,
                          n = nrow(use), events = sum(use$OS.event), beta = NA, se = NA,
                          hr = NA, ci_low = NA, ci_high = NA, wald_z = NA, p = NA,
                          concordance = NA, concordance_se = NA, status = "NOT_EVALUABLE_BY_CONTRACT"),
      ph = data.frame(family = family, variable = variable_id, term = "GLOBAL", chisq = NA, df = NA, p = NA,
                      status = "NOT_EVALUABLE_BY_CONTRACT"),
      fit = NULL, zph = NULL
    ))
  }
  fit <- tryCatch(
    coxph(Surv(OS.delay, OS.event) ~ x, data = use, ties = "efron", x = TRUE, y = TRUE, model = TRUE),
    error = function(e) NULL
  )
  if (is.null(fit) || any(!is.finite(coef(fit)))) {
    return(list(
      result = data.frame(family = family, variable = variable_id, comparison = comparison,
                          n = nrow(use), events = sum(use$OS.event), beta = NA, se = NA,
                          hr = NA, ci_low = NA, ci_high = NA, wald_z = NA, p = NA,
                          concordance = NA, concordance_se = NA, status = "MODEL_FAILED"),
      ph = data.frame(family = family, variable = variable_id, term = "GLOBAL", chisq = NA, df = NA, p = NA,
                      status = "MODEL_FAILED"), fit = NULL, zph = NULL
    ))
  }
  s <- summary(fit)
  zph <- cox.zph(fit, transform = "km")
  ztab <- as.data.frame(zph$table)
  ph <- data.frame(family = family, variable = variable_id, term = rownames(ztab),
                   chisq = ztab$chisq, df = ztab$df, p = ztab$p, status = "EVALUABLE")
  result <- data.frame(
    family = family, variable = variable_id, comparison = comparison,
    n = nrow(use), events = sum(use$OS.event), beta = unname(coef(fit)[1]),
    se = unname(s$coefficients[1, "se(coef)"]), hr = unname(s$conf.int[1, "exp(coef)"]),
    ci_low = unname(s$conf.int[1, "lower .95"]), ci_high = unname(s$conf.int[1, "upper .95"]),
    wald_z = unname(s$coefficients[1, "z"]), p = unname(s$coefficients[1, "Pr(>|z|)"]),
    concordance = unname(s$concordance[1]), concordance_se = unname(s$concordance[2]),
    status = "EVALUABLE"
  )
  list(result = result, ph = ph, fit = fit, zph = zph)
}

primary <- fit_cox(analysis, "core12_sd", "core12_score", "primary", "per 1 SD higher")
grade <- fit_cox(analysis, "grade_factor", "grade", "clinical_comparator", "G3 versus G2")

gene_fits <- lapply(core12, function(gene) {
  fit_cox(analysis, paste0(gene, "_sd"), gene, "core12_gene_secondary", "per 1 SD higher")
})
names(gene_fits) <- core12
gene_results <- do.call(rbind, lapply(gene_fits, `[[`, "result"))
gene_results$p_bh <- p.adjust(gene_results$p, method = "BH")

genomic_specs <- list(
  IDH = c("IDH_factor", "mutant versus wild type"),
  COL2A1 = c("COL2A1_factor", "mutant versus wild type"),
  TP53 = c("TP53_factor", "mutant versus wild type"),
  CDKN2A = c("CDKN2A_factor", "loss versus nonloss")
)
genomic_fits <- lapply(names(genomic_specs), function(id) {
  spec <- genomic_specs[[id]]
  fit_cox(analysis, spec[1], id, "clinical_genomic_secondary", spec[2])
})
names(genomic_fits) <- names(genomic_specs)
genomic_results <- do.call(rbind, lapply(genomic_fits, `[[`, "result"))
genomic_results$p_bh <- p.adjust(genomic_results$p, method = "BH")

primary_results <- rbind(primary$result, grade$result)
primary_results$p_bh <- NA_real_
ph_results <- do.call(rbind, c(
  list(primary$ph, grade$ph),
  lapply(gene_fits, `[[`, "ph"),
  lapply(genomic_fits, `[[`, "ph")
))

write.table(primary_results, file.path(result_dir, "gate15_primary_and_grade_cox.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gene_results, file.path(result_dir, "gate15_secondary_gene_cox.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genomic_results, file.path(result_dir, "gate15_clinical_genomic_cox.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ph_results, file.path(result_dir, "gate15_ph_diagnostics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Frozen median-split KM is descriptive, never a cutpoint search.
km_fit <- survfit(Surv(OS.delay, OS.event) ~ score_group, data = analysis)
km_test <- survdiff(Surv(OS.delay, OS.event) ~ score_group, data = analysis, rho = 0)
km_p <- pchisq(km_test$chisq, df = length(km_test$n) - 1L, lower.tail = FALSE)
km_summary <- summary(km_fit, censored = TRUE)
km_curve <- data.frame(
  time = km_summary$time, n_risk = km_summary$n.risk, n_event = km_summary$n.event,
  n_censor = km_summary$n.censor, survival = km_summary$surv,
  std_err = km_summary$std.err, lower = km_summary$lower, upper = km_summary$upper,
  score_group = sub("score_group=", "", km_summary$strata)
)
initial <- data.frame(time = 0, n_risk = as.numeric(table(analysis$score_group)[c("Low", "High")]),
                      n_event = 0, n_censor = 0, survival = 1, std_err = 0, lower = 1, upper = 1,
                      score_group = c("Low", "High"))
km_curve <- rbind(initial, km_curve)
risk_times <- c(0, 24, 48, 72, 96, 120)
risk_obj <- summary(km_fit, times = risk_times, extend = TRUE)
risk_table <- data.frame(time = risk_obj$time, n_risk = risk_obj$n.risk,
                         score_group = sub("score_group=", "", risk_obj$strata))
km_metrics <- data.frame(
  metric = c("frozen_median_56", "logrank_chisq", "logrank_p", "low_n", "low_events", "high_n", "high_events"),
  value = c(frozen_median, km_test$chisq, km_p,
            sum(analysis$score_group == "Low"), sum(analysis$OS.event[analysis$score_group == "Low"]),
            sum(analysis$score_group == "High"), sum(analysis$OS.event[analysis$score_group == "High"]))
)
write.table(km_curve, file.path(result_dir, "gate15_km_curve_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(risk_table, file.path(result_dir, "gate15_km_risk_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(km_metrics, file.path(result_dir, "gate15_km_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# RMST is not invoked unless the locked PH trigger fires.
primary_ph_p <- primary$ph$p[primary$ph$term == "x"]
rmst_status <- if (length(primary_ph_p) == 1L && !is.na(primary_ph_p) && primary_ph_p < 0.05) {
  group_support <- tapply(analysis$OS.delay, analysis$score_group, max)
  if (all(group_support >= 60)) "TRIGGERED_REQUIRES_RMST" else "NOT_EVALUABLE_TAU_SUPPORT"
} else {
  "NOT_TRIGGERED_PH_NOT_REJECTED"
}
write.table(data.frame(tau_months = 60, primary_ph_p = primary_ph_p, status = rmst_status),
            file.path(result_dir, "gate15_rmst_contract_status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Patient-level bootstrap optimism estimate for the single-variable primary model.
harrell_c <- function(fit, dat) {
  lp <- as.numeric(predict(fit, newdata = dat, type = "lp"))
  unname(concordance(Surv(OS.delay, OS.event) ~ lp, data = dat, reverse = TRUE)$concordance)
}
B <- 1000L
boot_rows <- vector("list", B)
for (b in seq_len(B)) {
  idx <- sample(seq_len(nrow(analysis)), replace = TRUE)
  train <- analysis[idx, , drop = FALSE]
  fit_b <- tryCatch(coxph(Surv(OS.delay, OS.event) ~ core12_sd, data = train, ties = "efron", x = TRUE),
                    error = function(e) NULL)
  if (is.null(fit_b) || !is.finite(coef(fit_b)[1])) {
    boot_rows[[b]] <- data.frame(iteration = b, c_train = NA, c_original = NA, optimism = NA)
  } else {
    c_train <- tryCatch(harrell_c(fit_b, train), error = function(e) NA_real_)
    c_original <- tryCatch(harrell_c(fit_b, analysis), error = function(e) NA_real_)
    boot_rows[[b]] <- data.frame(iteration = b, c_train = c_train, c_original = c_original,
                                 optimism = c_train - c_original)
  }
}
boot_c <- do.call(rbind, boot_rows)
apparent_c <- primary$result$concordance
mean_optimism <- mean(boot_c$optimism, na.rm = TRUE)
c_summary <- data.frame(
  n_bootstrap = B, n_valid = sum(complete.cases(boot_c)), apparent_c = apparent_c,
  apparent_c_se = primary$result$concordance_se, mean_optimism = mean_optimism,
  optimism_corrected_c = apparent_c - mean_optimism,
  bootstrap_resample_c_q025 = quantile(boot_c$c_train, 0.025, na.rm = TRUE),
  bootstrap_resample_c_q975 = quantile(boot_c$c_train, 0.975, na.rm = TRUE),
  interpretation = "patient-level bootstrap resample distribution and optimism estimate; not external validation"
)
write.table(boot_c, file.path(result_dir, "gate15_concordance_bootstrap.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(c_summary, file.path(result_dir, "gate15_concordance_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Figure G15_F01: published Nicolle Fig.4e KM grammar plus a conventional risk table.
km_curve$score_group <- factor(km_curve$score_group, levels = c("Low", "High"))
risk_table$score_group <- factor(risk_table$score_group, levels = c("Low", "High"))
p_km <- ggplot(km_curve, aes(x = time, y = survival, color = score_group)) +
  geom_step(linewidth = 1.15, direction = "hv") +
  geom_point(data = km_curve[km_curve$n_censor > 0, , drop = FALSE], shape = 3, size = 1.8, stroke = 0.65) +
  scale_color_manual(values = c(Low = unname(palette["low"]), High = unname(palette["high"]))) +
  scale_x_continuous(limits = c(0, 144), breaks = risk_times, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  annotate("text", x = 142, y = 0.08, hjust = 1,
           label = paste0("Log-rank p = ", format.pval(km_p, digits = 3, eps = 0.001)), size = 3.4) +
  labs(x = NULL, y = "Cumulative overall survival", color = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = c(0.82, 0.88), legend.background = element_blank(),
        axis.line = element_line(color = palette["ink"]),
        axis.text = element_text(color = palette["ink"]))
p_risk <- ggplot(risk_table, aes(x = time, y = score_group, label = n_risk, color = score_group)) +
  geom_text(aes(hjust = ifelse(time == 0, 0, 0.5)), size = 3.3, show.legend = FALSE) +
  scale_color_manual(values = c(Low = unname(palette["low"]), High = unname(palette["high"]))) +
  scale_x_continuous(limits = c(0, 144), breaks = risk_times, expand = c(0, 0)) +
  labs(x = "Time (months)", y = NULL, title = "Number at risk") +
  theme_classic(base_size = 10) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(color = c(palette["low"], palette["high"])),
        plot.title = element_text(size = 9, face = "plain"))
g_km <- p_km / p_risk + plot_layout(heights = c(4, 1.15))
save_png(file.path(figure_dir, "G15_F01_core12_km.png"), g_km, width = 6.3, height = 6.2)
ggsave(file.path(figure_dir, "G15_F01_core12_km.pdf"), g_km, width = 6.3, height = 6.2, device = cairo_pdf, bg = "white")

forest_grob <- function(tab, title, include_bh = FALSE) {
  tab <- tab[is.finite(tab$hr) & is.finite(tab$ci_low) & is.finite(tab$ci_high), , drop = FALSE]
  tab$y <- rev(seq_len(nrow(tab)))
  p_txt <- ifelse(tab$p < 0.001, "<0.001", formatC(tab$p, format = "f", digits = 3))
  table_df <- data.frame(
    Variable = tab$variable,
    N = tab$n,
    `Hazard ratio (95% CI)` = sprintf("%.2f (%.2f, %.2f)", tab$hr, tab$ci_low, tab$ci_high),
    P = p_txt,
    check.names = FALSE
  )
  if (include_bh) table_df$`BH P` <- ifelse(tab$p_bh < 0.001, "<0.001", formatC(tab$p_bh, format = "f", digits = 3))
  fills <- rep(c(palette["paper"], palette["altrow"]), length.out = nrow(table_df))
  tt <- ttheme_minimal(
    base_size = 9,
    core = list(bg_params = list(fill = fills, col = NA), fg_params = list(hjust = 0, x = 0.03)),
    colhead = list(bg_params = list(fill = palette["paper"], col = palette["ink"]),
                   fg_params = list(fontface = "plain", hjust = 0, x = 0.03))
  )
  table_part <- tableGrob(table_df, rows = NULL, theme = tt)
  xmin <- max(0.03, min(tab$ci_low) / 1.8)
  xmax <- max(tab$ci_high) * 1.8
  forest <- ggplot(tab, aes(y = y, x = hr, xmin = ci_low, xmax = ci_high)) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5,
                  fill = factor(y %% 2)), inherit.aes = FALSE, alpha = 1) +
    scale_fill_manual(values = c(`0` = unname(palette["altrow"]), `1` = unname(palette["paper"])), guide = "none") +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.55) +
    geom_segment(aes(x = ci_low, xend = ci_high, y = y, yend = y), linewidth = 0.7, color = palette["ink"]) +
    geom_point(shape = 15, size = 3.2, color = palette["ink"]) +
    scale_x_log10(limits = c(xmin, xmax)) +
    scale_y_continuous(limits = c(0.4, nrow(tab) + 0.6), breaks = NULL) +
    labs(x = "Hazard ratio", y = NULL) +
    theme_classic(base_size = 9) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  arrangeGrob(table_part, forest, ncol = 2, widths = c(3.7, 1.8), top = textGrob(title, gp = gpar(fontsize = 11)))
}

main_forest <- rbind(primary_results, genomic_results)
main_forest$variable <- c("core12 score (per SD)", "Grade G3 vs G2", "IDH mutant",
                          "COL2A1 mutant", "TP53 mutant", "CDKN2A loss")
main_forest$p_bh <- c(NA, NA, genomic_results$p_bh)
g_forest_main <- forest_grob(main_forest, "Overall survival: frozen score and separate clinical comparators", include_bh = TRUE)
save_png(file.path(figure_dir, "G15_F02_main_cox_forest.png"), g_forest_main, width = 10.3, height = 4.5, is_grob = TRUE)
ggsave(file.path(figure_dir, "G15_F02_main_cox_forest.pdf"), g_forest_main, width = 10.3, height = 4.5, device = cairo_pdf, bg = "white")

g_forest_gene <- forest_grob(gene_results, "Frozen core12 genes: separate univariable Cox models", include_bh = TRUE)
save_png(file.path(figure_dir, "G15_F02B_core12_gene_cox_forest.png"), g_forest_gene, width = 10.3, height = 7.0, is_grob = TRUE)
ggsave(file.path(figure_dir, "G15_F02B_core12_gene_cox_forest.pdf"), g_forest_gene, width = 10.3, height = 7.0, device = cairo_pdf, bg = "white")

# Figure G15_F03: standard scaled Schoenfeld diagnostics for the inferential models.
zph_source <- do.call(rbind, lapply(list(core12_score = primary$zph, grade = grade$zph), function(z) {
  id <- if (identical(z, primary$zph)) "core12_score" else "grade"
  data.frame(variable = id, transformed_time = z$x, scaled_schoenfeld = z$y[, 1])
}))
smooth_parts <- lapply(split(zph_source, zph_source$variable), function(dat) {
  fit_l <- loess(scaled_schoenfeld ~ transformed_time, data = dat, span = 0.8, degree = 1)
  grid_x <- seq(min(dat$transformed_time), max(dat$transformed_time), length.out = 100)
  pr <- predict(fit_l, newdata = data.frame(transformed_time = grid_x), se = TRUE)
  data.frame(variable = dat$variable[1], transformed_time = grid_x, fit = pr$fit,
             lower = pr$fit - 1.96 * pr$se.fit, upper = pr$fit + 1.96 * pr$se.fit)
})
zph_smooth <- do.call(rbind, smooth_parts)
write.table(zph_source, file.path(result_dir, "gate15_schoenfeld_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(zph_smooth, file.path(result_dir, "gate15_schoenfeld_smooth_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_zph <- ggplot(zph_source, aes(transformed_time, scaled_schoenfeld)) +
  geom_hline(yintercept = 0, color = palette["missing"], linewidth = 0.55) +
  geom_point(color = palette["ink"], size = 1.7) +
  geom_ribbon(data = zph_smooth, aes(x = transformed_time, ymin = lower, ymax = upper), inherit.aes = FALSE,
              fill = palette["lightblue"], alpha = 0.5) +
  geom_line(data = zph_smooth, aes(y = fit), color = palette["low"], linewidth = 0.9) +
  facet_wrap(~ variable, scales = "free_y", nrow = 1) +
  labs(x = "Transformed survival time", y = "Scaled Schoenfeld residual") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_rect(fill = "white", color = "black"))
save_png(file.path(figure_dir, "G15_F03_schoenfeld_diagnostics.png"), p_zph, width = 7.4, height = 3.4)
ggsave(file.path(figure_dir, "G15_F03_schoenfeld_diagnostics.pdf"), p_zph, width = 7.4, height = 3.4, device = cairo_pdf, bg = "white")

# Figure G15_F04: alteration matrix in the exact annotation grammar of Fig.4b.
heat <- g23[order(g23$core12_score, g23$Histology), , drop = FALSE]
heat$sample_order <- seq_len(nrow(heat))
tile_rows <- list()
add_tiles <- function(label, present, present_color, missing = rep(FALSE, nrow(heat))) {
  state <- ifelse(missing, "missing", ifelse(present, "present", "absent"))
  fill <- ifelse(state == "missing", palette["missing"], ifelse(state == "present", present_color, palette["paper"]))
  data.frame(sampleID = heat$sampleID, sample_order = heat$sample_order, feature = label, state = state, fill = fill)
}
tile_rows[["core"]] <- data.frame(sampleID = heat$sampleID, sample_order = heat$sample_order,
                                   feature = "Core12 group", state = heat$core12_group,
                                   fill = ifelse(heat$core12_group == "High", palette["high"], palette["low"]))
tile_rows[["g2"]] <- add_tiles("Grade G2", heat$Histology == "G2", palette["ink"])
tile_rows[["g3"]] <- add_tiles("Grade G3", heat$Histology == "G3", palette["ink"])
tile_rows[["idh1"]] <- add_tiles("IDH1", !is.na(heat$IDH1.AAmut) & heat$IDH1.AAmut != "wt", palette["idh"], is.na(heat$IDH1.AAmut))
tile_rows[["idh2"]] <- add_tiles("IDH2", !is.na(heat$IDH2.AAmut) & heat$IDH2.AAmut != "wt", palette["idh"], is.na(heat$IDH2.AAmut))
tile_rows[["tp53"]] <- add_tiles("TP53", heat$TP53_status == "mut", palette["tp53"], is.na(heat$TP53_status))
tile_rows[["col2a1"]] <- add_tiles("COL2A1", heat$COL2A1_status == "mut", palette["col2a1"], is.na(heat$COL2A1_status))
tile_rows[["cdkn2a"]] <- add_tiles("CDKN2A loss", heat$CDKN2A_status == "loss", palette["cdkn2a"], is.na(heat$CDKN2A_status))
tile_source <- do.call(rbind, tile_rows)
tile_source$feature <- factor(tile_source$feature,
                              levels = rev(c("Core12 group", "Grade G2", "Grade G3", "IDH1", "IDH2", "TP53", "COL2A1", "CDKN2A loss")))
write.table(tile_source, file.path(result_dir, "gate15_alteration_heatmap_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_heat <- ggplot(tile_source, aes(sample_order, feature, fill = fill)) +
  geom_tile(color = "#D0D0D0", linewidth = 0.15) +
  scale_fill_identity() +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  labs(x = paste0("G2/G3 tumors ordered by core12 score (n=", nrow(heat), ")"), y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank())
save_png(file.path(figure_dir, "G15_F04_clinical_alteration_heatmap.png"), p_heat, width = 9.2, height = 3.3)
ggsave(file.path(figure_dir, "G15_F04_clinical_alteration_heatmap.pdf"), p_heat, width = 9.2, height = 3.3, device = cairo_pdf, bg = "white")

primary_supported <- is.finite(primary$result$p) && primary$result$p < 0.05
grade_supported <- is.finite(grade$result$p) && grade$result$p < 0.05
gene_supported_n <- sum(gene_results$p_bh < 0.05, na.rm = TRUE)
genomic_supported_n <- sum(genomic_results$p_bh < 0.05, na.rm = TRUE)
gate_status <- if (primary_supported) "PASS_PRIMARY_EXPLORATORY_LOW_EVENTS" else "NO_PRIMARY_SURVIVAL_SUPPORT"
gate_summary <- data.frame(
  item = c("gate_status", "primary_core12_hr_per_sd", "primary_core12_ci95", "primary_core12_p",
           "primary_ph_p", "grade_g3_vs_g2_hr", "grade_p", "km_logrank_p",
           "harrell_c_apparent", "harrell_c_optimism_corrected",
           "core12_genes_bh_lt_0.05", "clinical_genomics_bh_lt_0.05", "rmst_status"),
  value = c(gate_status, sprintf("%.6f", primary$result$hr),
            sprintf("%.6f to %.6f", primary$result$ci_low, primary$result$ci_high),
            sprintf("%.8g", primary$result$p), sprintf("%.8g", primary_ph_p),
            sprintf("%.6f", grade$result$hr), sprintf("%.8g", grade$result$p),
            sprintf("%.8g", km_p), sprintf("%.6f", apparent_c),
            sprintf("%.6f", c_summary$optimism_corrected_c), gene_supported_n,
            genomic_supported_n, rmst_status)
)
write.table(gate_summary, file.path(result_dir, "gate15_gate_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(gate_status, file.path(result_dir, "gate15_status.txt"))

input_fingerprints <- data.frame(
  file = required_inputs,
  bytes = file.info(required_inputs)$size,
  sha256 = vapply(required_inputs, digest, FUN.VALUE = character(1), algo = "sha256", file = TRUE)
)
write.table(input_fingerprints, file.path(result_dir, "gate15_input_fingerprints.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

environment <- list(
  timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE),
  R = R.version.string,
  platform = R.version$platform,
  packages = as.list(vapply(c("survival", "readxl", "ggplot2", "gridExtra", "patchwork", "digest", "jsonlite"),
                            function(pkg) as.character(packageVersion(pkg)), character(1))),
  seed = 150019L,
  bootstrap_iterations = B
)
write_json(environment, file.path(result_dir, "gate15_environment.json"), pretty = TRUE, auto_unbox = TRUE)

figure_manifest <- data.frame(
  figure_id = c("G15_F01", "G15_F01", "G15_F02", "G15_F02", "G15_F02B", "G15_F02B",
                "G15_F03", "G15_F03", "G15_F04", "G15_F04"),
  file = c("G15_F01_core12_km.png", "G15_F01_core12_km.pdf",
           "G15_F02_main_cox_forest.png", "G15_F02_main_cox_forest.pdf",
           "G15_F02B_core12_gene_cox_forest.png", "G15_F02B_core12_gene_cox_forest.pdf",
           "G15_F03_schoenfeld_diagnostics.png", "G15_F03_schoenfeld_diagnostics.pdf",
           "G15_F04_clinical_alteration_heatmap.png", "G15_F04_clinical_alteration_heatmap.pdf"),
  plot_type = c(rep("Kaplan-Meier with risk table", 2), rep("Cox forest table", 4),
                rep("scaled Schoenfeld residual diagnostic", 2), rep("annotated alteration heatmap", 2)),
  published_source = c(rep("Nicolle et al. Nature Communications 2019", 6),
                       rep("Grambsch and Therneau Biometrika 1994", 2),
                       rep("Nicolle et al. Nature Communications 2019", 2)),
  source_panel = c(rep("Fig.4e", 2), rep("Fig.4f", 4), rep("standard published diagnostic", 2), rep("Fig.4b", 2)),
  palette_file = "config/gate15_published_palette.tsv",
  source_table = c(rep("results/gate15/gate15_km_curve_source.tsv", 2),
                   rep("results/gate15/gate15_primary_and_grade_cox.tsv", 2),
                   rep("results/gate15/gate15_secondary_gene_cox.tsv", 2),
                   rep("results/gate15/gate15_schoenfeld_source.tsv", 2),
                   rep("results/gate15/gate15_alteration_heatmap_source.tsv", 2)),
  status = "GENERATED_BY_LOCKED_CONTRACT"
)
write.table(figure_manifest, file.path(result_dir, "gate15_figure_provenance_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(gate_status, "\n")
cat("Primary core12 HR per SD:", primary$result$hr, "95% CI", primary$result$ci_low, primary$result$ci_high,
    "P", primary$result$p, "\n")
cat("Primary PH P:", primary_ph_p, "\n")
cat("Grade comparator P:", grade$result$p, "\n")
cat("Core12 genes at BH<0.05:", gene_supported_n, "of", length(core12), "\n")
cat("Clinical genomic features at BH<0.05:", genomic_supported_n, "of", nrow(genomic_results), "\n")
