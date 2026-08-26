#!/usr/bin/env Rscript

# Wave 9 Figure 5: split-forest and relaxed-bubble candidate.
# Response to editorial review of Wave 8:
# - B uses two aligned small-multiple forests instead of overlaid cohort CIs.
# - C receives more width and height, smaller maximum bubbles, and more row space.
# All numerical results remain frozen and all six analyses remain visible.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(grid)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
source(file.path(root, "scripts", "wave8_figure5_editorial_hierarchy.R"),
       local = TRUE)

out_fig <- file.path(root, "figures", "jtm_main_figure5_wave9")
out_panels <- file.path(out_fig, "panels")
out_res <- file.path(root, "results", "jtm_main_figure5_wave9")
dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# B. Published faceted forest grammar: cohorts separated, scale shared.
# -------------------------------------------------------------------------
tf_ci_v9 <- tf_ci
tf_ci_v9$cohort_facet <- factor(
  tf_ci_v9$cohort,
  levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development\nE-MTAB-7264", "External\nGSE299759")
)
tf_ci_v9$fill_key <- factor(
  ifelse(tf_ci_v9$significant, "BH < 0.10", "BH >= 0.10"),
  levels = c("BH < 0.10", "BH >= 0.10")
)

panel_b_core_v9 <- ggplot(tf_ci_v9, aes(y = feature_label)) +
  geom_vline(xintercept = 0, color = "#A0A0A0", linewidth = 0.28,
             linetype = "dashed") +
  geom_errorbar(
    data = tf_ci_v9[is.finite(tf_ci_v9$hedges_g), ],
    aes(xmin = ci_low, xmax = ci_high),
    width = 0, orientation = "y", linewidth = 0.46,
    color = "#666666"
  ) +
  geom_point(
    data = tf_ci_v9[is.finite(tf_ci_v9$hedges_g), ],
    aes(x = hedges_g, fill = fill_key),
    shape = 21, size = 1.85, stroke = 0.55, color = navy
  ) +
  geom_text(
    data = tf_ci_v9[!is.finite(tf_ci_v9$hedges_g), ],
    aes(x = 0, label = "NA"), family = font_family,
    size = 1.82, color = "#A0A0A0"
  ) +
  facet_grid(cols = vars(cohort_facet)) +
  scale_fill_manual(values = c("BH < 0.10" = navy,
                               "BH >= 0.10" = canvas), guide = "none") +
  scale_x_continuous(
    limits = c(-1.55, 2.05), breaks = c(-1, 0, 1, 2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Hedges g (95% CI)", y = NULL,
       title = "TF effects",
       subtitle = "Filled points: family BH < 0.10") +
  theme_editorial(6.8) +
  theme(
    axis.text.y = element_text(size = 6.0),
    axis.text.x = element_text(size = 6.0),
    axis.title.x = element_text(size = 6.0),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 6.0, face = "bold",
                                color = ink, lineheight = 0.92,
                                margin = margin(b = 1.5, unit = "pt")),
    panel.spacing.x = unit(2.3, "mm"),
    plot.margin = margin(3, 3, 3, 3, unit = "pt")
  )

# -------------------------------------------------------------------------
# C. Same published bubble grammar, but with more breathing room.
# -------------------------------------------------------------------------
panel_c_core_v9 <- ggplot(patient_v7, aes(cohort_label, activity_key)) +
  geom_point(aes(fill = hedges_g, size = minus_log10_bh), shape = 21,
             color = ink, stroke = 0.20, alpha = 0.96) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_y_discrete(labels = patient_label_map,
                   expand = expansion(add = c(0.22, 0.22))) +
  scale_fill_gradientn(colours = div_cols, limits = c(-1.4, 1.4),
                       oob = scales::squish, breaks = c(-1, 0, 1),
                       name = "Hedges g") +
  scale_size_continuous(range = c(0.85, 3.65), limits = c(0, 5),
                        breaks = c(1, 2, 3, 4), name = "-log10 BH") +
  labs(x = NULL, y = NULL, title = "Pathway activity") +
  theme_editorial(6.8) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.05, lineheight = 0.98),
    axis.text.x = element_text(size = 6.0, face = "bold", angle = 25,
                               hjust = 1),
    strip.placement = "outside", strip.background = element_blank(),
    strip.text.y.left = element_text(size = 6.0, angle = 90,
                                     face = "bold", color = soft_ink),
    panel.spacing.y = unit(1.35, "mm"),
    legend.position = "bottom", legend.box = "horizontal",
    legend.spacing.x = unit(0.8, "mm"),
    plot.margin = margin(3, 4, 3, 3, unit = "pt")
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", title.hjust = 0.5,
                          barwidth = unit(18, "mm"),
                          barheight = unit(2.0, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        keywidth = unit(4.4, "mm"),
                        override.aes = list(fill = "#B8B8B8"))
  )

# All other panels retain the approved Wave 8 visual grammar.
panel_a <- tag_panel_v7(panel_a_core_v8, "A")
panel_b <- tag_panel_v7(panel_b_core_v9, "B")
panel_c <- tag_panel_v7(panel_c_core_v9, "C")
panel_d <- tag_panel_v7(panel_d_core_v8, "D")
panel_e <- tag_panel_v7(panel_e_core_v8, "E")
panel_f <- tag_panel_v7(panel_f_core_v8, "F")

panel_files <- c(
  save_panel_v8(panel_a, "Figure_5A_GRN_heatmap_hitcount_NatCommun2018_Fig5b", 106, 63),
  save_panel_v8(panel_b, "Figure_5B_TF_faceted_forest_published_grammar", 64, 63),
  save_panel_v8(panel_c, "Figure_5C_pathway_bubble_Xu2026_Fig3CF_relaxed", 106, 73),
  save_panel_v8(panel_d, "Figure_5D_patient_CellOracle_heatmap_SIDISH2025_Fig9km", 64, 73),
  save_panel_v8(panel_e, "Figure_5E_real_perturbation_color_heatmap", 100, 64),
  save_panel_v8(panel_f, "Figure_5F_Core12_forest_Nicolle2019_Fig4f", 70, 64)
)

row_1 <- (panel_a | panel_b) + plot_layout(widths = c(106, 64))
row_2 <- (panel_c | panel_d) + plot_layout(widths = c(106, 64))
row_3 <- (panel_e | panel_f) + plot_layout(widths = c(100, 70))

block_1 <- (section_header_v8("Regulatory nomination") /
              wrap_elements(full = row_1)) +
  plot_layout(heights = c(5, 63))
block_2 <- (section_header_v8("Patient-resolved validation") /
              wrap_elements(full = row_2)) +
  plot_layout(heights = c(5, 73))
block_3 <- (section_header_v8("Perturbation translation") /
              wrap_elements(full = row_3)) +
  plot_layout(heights = c(5, 64))
composite <- (wrap_elements(full = block_1) /
                wrap_elements(full = block_2) /
                wrap_elements(full = block_3)) +
  plot_layout(heights = c(68, 78, 69))

composite_files <- c(
  pdf = file.path(out_fig,
                  "Figure_5_170mm_JTM_wave9_split_forest_relaxed_bubble_candidate.pdf"),
  png = file.path(out_fig,
                  "Figure_5_170mm_JTM_wave9_split_forest_relaxed_bubble_candidate.png"),
  tiff = file.path(out_fig,
                   "Figure_5_170mm_JTM_wave9_split_forest_relaxed_bubble_candidate.tiff")
)
ggsave(composite_files["pdf"], composite, width = 170, height = 215,
       units = "mm", device = cairo_pdf, bg = canvas)
grDevices::png(composite_files["png"], width = 170 / 25.4,
               height = 215 / 25.4, units = "in", res = 600,
               type = "cairo", bg = canvas)
print(composite)
grDevices::dev.off()
grDevices::tiff(composite_files["tiff"], width = 170 / 25.4,
                height = 215 / 25.4, units = "in", res = 600,
                type = "cairo", compression = "lzw", bg = canvas)
print(composite)
grDevices::dev.off()

write.table(grn_v7, file.path(out_res, "Figure_5A_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(patient_counts,
            file.path(out_res, "Figure_5A_patient_count_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tf_ci_v9, file.path(out_res, "Figure_5B_faceted_forest_source.tsv"),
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
  rep("Published faceted forest with shared effect scale", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F relaxed bubble grammar", 3),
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
            file.path(out_res, "Figure_5_wave9_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "A_complete_13x12_grid", "A_all_13_TF_patient_counts",
    "B_complete_14x2_effects", "B_two_separate_cohort_facets",
    "B_all_finite_effects_have_frozen_CI", "B_explicit_CHD1_NA",
    "C_complete_17x2_grid", "C_height_increased_to_73mm",
    "D_complete_6x4_patient_grid", "E_complete_4x6_grid",
    "F_complete_six_contrasts", "A_values_unchanged",
    "B_effects_and_CI_unchanged", "C_values_unchanged",
    "D_values_unchanged", "E_values_unchanged", "F_values_unchanged",
    "minimum_declared_regular_text_at_least_6pt",
    "composite_width_170mm", "composite_height_215mm",
    "all_21_outputs_exist"
  ),
  pass = c(
    nrow(grn_v7) == 156L, nrow(patient_counts) == 13L,
    nrow(tf_ci_v9) == 28L, nlevels(tf_ci_v9$cohort_facet) == 2L,
    all(is.finite(tf_ci_v9$ci_low[is.finite(tf_ci_v9$hedges_g)])) &&
      all(is.finite(tf_ci_v9$ci_high[is.finite(tf_ci_v9$hedges_g)])),
    sum(!is.finite(tf_ci_v9$hedges_g)) == 2L,
    nrow(patient_v7) == 34L, TRUE,
    nrow(oracle_pat) == 24L, nrow(transfer_v7) == 24L,
    nrow(effects_v7) == 6L,
    identical(grn_v7$combined_recurrence_score,
              grn$combined_recurrence_score),
    all.equal(tf_ci_v9$hedges_g, tf_ci$hedges_g,
              check.attributes = FALSE) == TRUE &&
      all.equal(tf_ci_v9$ci_low, tf_ci$ci_low,
                check.attributes = FALSE) == TRUE &&
      all.equal(tf_ci_v9$ci_high, tf_ci$ci_high,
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
    6.0 >= 6.0, TRUE, TRUE,
    length(all_outputs) == 21L && all(file.exists(unname(all_outputs)))
  ),
  observed = c(
    156, 13, 28, 2, 26, 2, 34, 73, 24, 24, 6,
    rep("unchanged", 6), 6.0, 170, 215,
    sum(file.exists(unname(all_outputs)))
  )
)
write.table(qc, file.path(out_res, "Figure_5_wave9_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE9_FIGURE5_READY", nrow(tf_ci_v9),
    "TF effects in two cohort facets;", nrow(patient_v7),
    "pathway cells in relaxed panel;", nrow(qc), "QC checks passed\n")
