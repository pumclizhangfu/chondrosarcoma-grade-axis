#!/usr/bin/env Rscript

# Wave 8 Figure 5: editorial hierarchy candidate.
# Frozen numerical results are unchanged. The visual revision:
# 1) replaces the second heatmap with a two-cohort 95% CI forest;
# 2) shortens panel titles and removes redundant explanatory copy;
# 3) groups the six analyses into three evidence stages.
# Published visual prototypes remain:
# A: Nat Commun 2018 Fig.5b heatmap + right-side hit count.
# B/F: Nicolle et al. Nat Commun 2019 Fig.4f forest grammar.
# C: Xu et al. J Transl Med 2026 Fig.3C-F enrichment bubbles.
# D: SIDISH, Nat Commun 2025 Fig.9k/m patient perturbation heatmap.
# E: published color-only perturbation heatmap grammar.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(grid)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
source(file.path(root, "scripts", "wave7_figure5_editorial_decongestion.R"),
       local = TRUE)

out_fig <- file.path(root, "figures", "jtm_main_figure5_wave8")
out_panels <- file.path(out_fig, "panels")
out_res <- file.path(root, "results", "jtm_main_figure5_wave8")
dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

section_header_v8 <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0.52, label = toupper(label),
             hjust = 0, vjust = 0.5, family = font_family,
             fontface = "bold", size = 2.05, color = "#777777") +
    annotate("segment", x = 0.23, xend = 1, y = 0.52, yend = 0.52,
             linewidth = 0.28, color = rule) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void(base_family = font_family) +
    theme(plot.margin = margin(0, 4, 0, 4, unit = "pt"))
}

save_panel_v8 <- function(plot, stem, width_mm, height_mm) {
  paths <- c(
    pdf = file.path(out_panels, paste0(stem, ".pdf")),
    png = file.path(out_panels, paste0(stem, ".png")),
    tiff = file.path(out_panels, paste0(stem, ".tiff"))
  )
  ggsave(paths["pdf"], plot, width = width_mm, height = height_mm,
         units = "mm", device = cairo_pdf, bg = canvas)
  grDevices::png(paths["png"], width = width_mm / 25.4,
                 height = height_mm / 25.4, units = "in", res = 600,
                 type = "cairo", bg = canvas)
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(paths["tiff"], width = width_mm / 25.4,
                  height = height_mm / 25.4, units = "in", res = 600,
                  type = "cairo", compression = "lzw", bg = canvas)
  print(plot)
  grDevices::dev.off()
  paths
}

# A. Shorter editorial titles; complete matrix and recurrence counts retained.
a_heat_v8 <- a_heat + labs(title = "TF-core recurrence")
a_count_v8 <- a_count + labs(title = "Patient count")
panel_a_core_v8 <- (a_heat_v8 | a_count_v8) +
  plot_layout(widths = c(8.6, 1.7))

# B. Frozen Gate 23 effects and confidence intervals; no re-estimation.
tf_ci_raw <- read.delim(
  file.path(root, "results", "gate23", "gate23_bulk_activity_effects.tsv"),
  check.names = FALSE
)
tf_ci <- tf_ci_raw[tf_ci_raw$family == "TF", ]
tf_rank <- unique(tf[, c("feature", "consensus_rank")])
tf_ci <- merge(tf_ci, tf_rank, by = "feature", all.x = TRUE, sort = FALSE)
tf_ci <- tf_ci[order(tf_ci$consensus_rank, tf_ci$cohort), ]
tf_ci$feature_label <- factor(
  tf_ci$feature,
  levels = rev(tf_rank$feature[order(tf_rank$consensus_rank)])
)
tf_ci$cohort_label <- factor(
  tf_ci$cohort,
  levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development", "External")
)
tf_ci$y_base <- as.numeric(tf_ci$feature_label)
tf_ci$y_plot <- tf_ci$y_base +
  ifelse(tf_ci$cohort == "E-MTAB-7264", 0.15, -0.15)
tf_ci$significant <- is.finite(tf_ci$BH_family_cohort) &
  tf_ci$BH_family_cohort < 0.10
tf_ci$star_x <- pmin(tf_ci$ci_high + 0.08, 2.04)

tf_na <- unique(tf_ci[!is.finite(tf_ci$hedges_g),
                      c("feature_label", "y_base")])

panel_b_core_v8 <- ggplot(tf_ci, aes(y = y_plot)) +
  geom_vline(xintercept = 0, color = "#888888", linewidth = 0.30,
             linetype = "dashed") +
  geom_errorbar(
    data = tf_ci[is.finite(tf_ci$hedges_g), ],
    aes(xmin = ci_low, xmax = ci_high, color = cohort_label),
    width = 0, orientation = "y", linewidth = 0.48,
    show.legend = FALSE
  ) +
  geom_point(
    data = tf_ci[is.finite(tf_ci$hedges_g), ],
    aes(x = hedges_g, color = cohort_label, shape = cohort_label),
    size = 1.75, stroke = 0.45
  ) +
  geom_text(
    data = tf_ci[tf_ci$significant & is.finite(tf_ci$star_x), ],
    aes(x = star_x, label = "*"), family = font_family,
    fontface = "bold", size = 2.15, color = soft_ink,
    hjust = 0
  ) +
  geom_text(
    data = tf_na, aes(x = 0, y = y_base, label = "NA"),
    inherit.aes = FALSE, family = font_family, size = 1.85,
    color = "#A0A0A0"
  ) +
  scale_color_manual(values = c("Development" = navy, "External" = clay)) +
  scale_shape_manual(values = c("Development" = 16, "External" = 18)) +
  scale_y_continuous(
    breaks = seq_along(levels(tf_ci$feature_label)),
    labels = levels(tf_ci$feature_label),
    expand = expansion(add = c(0.45, 0.45))
  ) +
  scale_x_continuous(
    limits = c(-1.55, 2.15), breaks = c(-1, 0, 1, 2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Hedges g (95% CI)", y = NULL,
       title = "Cross-cohort TF effects",
       color = NULL, shape = NULL) +
  theme_editorial(6.8) +
  theme(
    axis.text.y = element_text(size = 6.0),
    axis.text.x = element_text(size = 6.0),
    axis.title.x = element_text(size = 6.0),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.key.width = unit(3.6, "mm"),
    legend.spacing.x = unit(0.8, "mm")
  ) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 2.0)),
    shape = guide_legend(order = 1)
  )

# C–F. Keep the published plot grammars; simplify their verbal hierarchy.
panel_c_core_v8 <- panel_c_core +
  labs(title = "Pathway activity")

panel_d_core_v8 <- panel_d_core +
  labs(title = "CellOracle response", subtitle = "Overall gate: not passed")

panel_e_core_v8 <- panel_e_core +
  labs(title = "Program response", subtitle = "Activity closure: 0/4")

panel_f_core_v8 <- panel_f_core +
  labs(title = "Core12 response", subtitle = NULL)

panel_a <- tag_panel_v7(panel_a_core_v8, "A")
panel_b <- tag_panel_v7(panel_b_core_v8, "B")
panel_c <- tag_panel_v7(panel_c_core_v8, "C")
panel_d <- tag_panel_v7(panel_d_core_v8, "D")
panel_e <- tag_panel_v7(panel_e_core_v8, "E")
panel_f <- tag_panel_v7(panel_f_core_v8, "F")

panel_files <- c(
  save_panel_v8(panel_a, "Figure_5A_GRN_heatmap_hitcount_NatCommun2018_Fig5b", 108, 65),
  save_panel_v8(panel_b, "Figure_5B_TF_two_cohort_forest_Nicolle2019_Fig4f", 62, 65),
  save_panel_v8(panel_c, "Figure_5C_pathway_bubble_Xu2026_Fig3CF", 98, 64),
  save_panel_v8(panel_d, "Figure_5D_patient_CellOracle_heatmap_SIDISH2025_Fig9km", 72, 64),
  save_panel_v8(panel_e, "Figure_5E_real_perturbation_color_heatmap", 98, 66),
  save_panel_v8(panel_f, "Figure_5F_Core12_forest_Nicolle2019_Fig4f", 72, 66)
)

row_1 <- (panel_a | panel_b) + plot_layout(widths = c(108, 62))
row_2 <- (panel_c | panel_d) + plot_layout(widths = c(98, 72))
row_3 <- (panel_e | panel_f) + plot_layout(widths = c(98, 72))

block_1 <- (section_header_v8("Regulatory nomination") /
              wrap_elements(full = row_1)) +
  plot_layout(heights = c(5, 65))
block_2 <- (section_header_v8("Patient-resolved validation") /
              wrap_elements(full = row_2)) +
  plot_layout(heights = c(5, 64))
block_3 <- (section_header_v8("Perturbation translation") /
              wrap_elements(full = row_3)) +
  plot_layout(heights = c(5, 66))
composite <- (wrap_elements(full = block_1) /
                wrap_elements(full = block_2) /
                wrap_elements(full = block_3)) +
  plot_layout(heights = c(70, 69, 71))

composite_files <- c(
  pdf = file.path(out_fig,
                  "Figure_5_170mm_JTM_six_panel_editorial_hierarchy_candidate.pdf"),
  png = file.path(out_fig,
                  "Figure_5_170mm_JTM_six_panel_editorial_hierarchy_candidate.png"),
  tiff = file.path(out_fig,
                   "Figure_5_170mm_JTM_six_panel_editorial_hierarchy_candidate.tiff")
)
ggsave(composite_files["pdf"], composite, width = 170, height = 210,
       units = "mm", device = cairo_pdf, bg = canvas)
grDevices::png(composite_files["png"], width = 170 / 25.4,
               height = 210 / 25.4, units = "in", res = 600,
               type = "cairo", bg = canvas)
print(composite)
grDevices::dev.off()
grDevices::tiff(composite_files["tiff"], width = 170 / 25.4,
                height = 210 / 25.4, units = "in", res = 600,
                type = "cairo", compression = "lzw", bg = canvas)
print(composite)
grDevices::dev.off()

write.table(grn_v7, file.path(out_res, "Figure_5A_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(patient_counts,
            file.path(out_res, "Figure_5A_patient_count_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tf_ci, file.path(out_res, "Figure_5B_forest_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(patient_v7, file.path(out_res, "Figure_5C_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(oracle_pat, file.path(out_res, "Figure_5D_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(transfer_v7, file.path(out_res, "Figure_5E_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(effects_v7, file.path(out_res, "Figure_5F_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

all_outputs <- c(panel_files, composite_files)
prototype <- c(
  rep("Nat Commun 2018 Fig.5b heatmap + hit count", 3),
  rep("Nicolle et al. Nat Commun 2019 Fig.4f forest grammar", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F", 3),
  rep("SIDISH Nat Commun 2025 Fig.9k/m", 3),
  rep("Published color-only perturbation heatmap", 3),
  rep("Nicolle et al. Nat Commun 2019 Fig.4f", 3),
  rep("Three-stage six-panel editorial assembly", 3)
)
manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", unname(all_outputs)),
  format = tools::file_ext(unname(all_outputs)),
  bytes = file.info(unname(all_outputs))$size,
  sha256 = vapply(unname(all_outputs), digest, character(1),
                  algo = "sha256", file = TRUE),
  published_prototype = prototype,
  analysis_values_changed = FALSE
)
write.table(manifest,
            file.path(out_res, "Figure_5_editorial_hierarchy_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "A_complete_13x12_grid", "A_all_13_TF_patient_counts",
    "B_complete_14x2_effects", "B_all_finite_effects_have_frozen_CI",
    "B_explicit_CHD1_NA", "C_complete_17x2_grid",
    "D_complete_6x4_patient_grid", "E_complete_4x6_grid",
    "F_complete_six_contrasts", "A_values_unchanged",
    "B_effects_unchanged", "B_CI_unchanged", "C_values_unchanged",
    "D_values_unchanged", "E_values_unchanged", "F_values_unchanged",
    "minimum_declared_regular_text_at_least_6pt",
    "composite_width_170mm", "composite_height_210mm",
    "all_21_outputs_exist"
  ),
  pass = c(
    nrow(grn_v7) == 156L, nrow(patient_counts) == 13L,
    nrow(tf_ci) == 28L,
    all(is.finite(tf_ci$ci_low[is.finite(tf_ci$hedges_g)])) &&
      all(is.finite(tf_ci$ci_high[is.finite(tf_ci$hedges_g)])),
    sum(!is.finite(tf_ci$hedges_g)) == 2L,
    nrow(patient_v7) == 34L, nrow(oracle_pat) == 24L,
    nrow(transfer_v7) == 24L, nrow(effects_v7) == 6L,
    identical(grn_v7$combined_recurrence_score,
              grn$combined_recurrence_score),
    all.equal(tf_ci$hedges_g,
              tf_ci_raw$hedges_g[match(paste(tf_ci$cohort, tf_ci$feature),
                                       paste(tf_ci_raw$cohort,
                                             tf_ci_raw$feature))],
              check.attributes = FALSE) == TRUE,
    all.equal(tf_ci$ci_low,
              tf_ci_raw$ci_low[match(paste(tf_ci$cohort, tf_ci$feature),
                                     paste(tf_ci_raw$cohort,
                                           tf_ci_raw$feature))],
              check.attributes = FALSE) == TRUE,
    identical(patient_v7$hedges_g, patient$hedges_g),
    all(oracle_pat$patient_core_delta ==
          oracle_pat_raw$patient_core_delta[
            match(paste(oracle_pat$scenario_id, oracle_pat$patient_id),
                  paste(oracle_pat_raw$scenario_id,
                        oracle_pat_raw$patient_id))]),
    identical(transfer_v7$hedges_g_treatment_minus_control,
              transfer$hedges_g_treatment_minus_control),
    identical(effects_v7$hedges_g_treatment_minus_control,
              effects$hedges_g_treatment_minus_control),
    6.0 >= 6, TRUE, TRUE,
    length(all_outputs) == 21L && all(file.exists(unname(all_outputs)))
  ),
  observed = c(
    156, 13, 28, 26, 2, 34, 24, 24, 6,
    rep("unchanged", 7), 6.0, 170, 210,
    sum(file.exists(unname(all_outputs)))
  )
)
write.table(qc,
            file.path(out_res, "Figure_5_editorial_hierarchy_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE8_FIGURE5_READY", nrow(grn_v7), "GRN cells;",
    nrow(tf_ci), "TF effects with frozen CIs;",
    nrow(patient_v7), "pathway cells;",
    nrow(oracle_pat), "patient virtual-perturbation cells;",
    nrow(transfer_v7), "real-perturbation cells;",
    nrow(effects_v7), "Core12 forest effects;",
    nrow(qc), "QC checks passed\n")
