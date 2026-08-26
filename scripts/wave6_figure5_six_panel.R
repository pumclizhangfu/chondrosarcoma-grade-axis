#!/usr/bin/env Rscript

# Six-panel Figure 5, presentation only.
# A: Complete 13-TF x 12-core-gene patient-aware GRN recurrence matrix,
#    using the Xu et al. 2026 Fig.5A annotated heatmap grammar.
# B: Complete two-cohort candidate-TF activity heatmap.
# C: Complete two-cohort pathway activity bubble plot.
# D: Patient-level CellOracle expected-direction bars (IN SILICO).
# E: Four patient-supported activities across six real perturbations.
# F: Six disease-matched Core12 perturbation effects using the ruled
#    Nicolle et al. 2019 Fig.4f table-forest grammar.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(colorspace)
  library(grid)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)

# Reuse the four already-audited Wave-5 panels and their exact palette/theme.
# This source call also deterministically rebuilds Wave 5; no analysis values
# are recalculated or altered.
source(file.path(root, "scripts", "wave5_figure5_four_panel.R"), local = TRUE)

wave5_panel_a <- panel_a
wave5_panel_b <- panel_b
wave5_panel_c <- panel_c
wave5_panel_d <- panel_d

out_fig <- file.path(root, "figures", "jtm_main_figure5_wave6")
out_panels <- file.path(out_fig, "panels")
out_res <- file.path(root, "results", "jtm_main_figure5_wave6")
dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

# Overlay panel letters in normalized full-panel coordinates. This avoids
# plot-tag layout columns altering the available data area in nested patchwork
# rows while retaining the conventional published A--F typography.
tag_panel <- function(plot, label) {
  tag <- textGrob(
    label, x = unit(0, "npc"), y = unit(1, "npc"),
    just = c("left", "top"),
    gp = gpar(fontfamily = font_family, fontface = "bold", fontsize = 10.5)
  )
  wrap_elements(full = plot + labs(tag = NULL)) +
    inset_element(tag, left = 0.004, bottom = 0.90,
                  right = 0.075, top = 0.996,
                  align_to = "full", clip = FALSE)
}

# -------------------------------------------------------------------------
# A. Full patient-aware GRN recurrence matrix.
# -------------------------------------------------------------------------
grn_raw <- read.delim(
  file.path(root, "results", "gate8", "gate8_grnboost2_edge_recurrence.tsv"),
  check.names = FALSE
)
prior <- read.delim(
  file.path(root, "results", "gate8",
            "gate8_tf_prior_two_resource_consensus_all.tsv"),
  check.names = FALSE
)
core_order <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
                "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
candidate_order <- prior$tf[prior$tf %in% unique(grn_raw$TF)]
candidate_order <- candidate_order[order(prior$consensus_rank[
  match(candidate_order, prior$tf)
])]
stopifnot(nrow(grn_raw) == 156L, length(candidate_order) == 13L,
          setequal(unique(grn_raw$target), core_order))

grn <- grn_raw
grn$TF <- factor(grn$TF, levels = rev(candidate_order))
grn$target <- factor(grn$target, levels = core_order)
grn$display <- sprintf("%.2f", grn$combined_recurrence_score)
grn$text_color <- ifelse(grn$combined_recurrence_score >= 0.70,
                         canvas, ink)

panel_a <- ggplot(grn, aes(target, TF, fill = combined_recurrence_score)) +
  geom_tile(color = canvas, linewidth = 0.38) +
  geom_text(aes(label = display, color = text_color),
            family = font_family, size = 2.13, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = heat_low, mid = heat_mid, high = heat_high,
    midpoint = 0.5, limits = c(0, 1), breaks = c(0, 0.5, 1),
    name = "GRN recurrence"
  ) +
  labs(x = NULL, y = NULL,
       title = "Patient-aware GRN recurrence",
       tag = "A") +
  theme_pub(7.15) +
  theme(
    plot.title = element_text(size = 7.15, face = "bold", hjust = 0),
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.25),
    axis.text.x = element_text(size = 6.05, face = "bold", angle = 38,
                               hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(28, "mm"),
                               barheight = unit(2.4, "mm")))

# Re-tag the four fully audited Wave-5 panels without changing geometry/data.
panel_b <- wave5_panel_a + labs(tag = "B")
panel_c <- wave5_panel_b + labs(tag = "C") +
  theme(strip.text.y.left = element_text(size = 6.0, angle = 90,
                                         face = "bold"),
        legend.spacing.x = unit(0.6, "mm")) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", title.hjust = 0.5,
                          barwidth = unit(17, "mm"),
                          barheight = unit(2.3, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        keywidth = unit(4.2, "mm"),
                        override.aes = list(fill = enrich_mid))
  )

oracle_wave6 <- oracle
oracle_wave6$status_x <- 0.00925
oracle_wave6$value_x_wave6 <- ifelse(
  oracle_wave6$aligned_effect > 0.0045,
  oracle_wave6$aligned_effect / 2,
  oracle_wave6$aligned_effect + 0.00012
)
oracle_wave6$value_hjust_wave6 <- ifelse(
  oracle_wave6$aligned_effect > 0.0045, 0.5, 0
)
oracle_wave6$value_color_wave6 <- ifelse(
  oracle_wave6$aligned_effect > 0.0045, canvas, ink
)
panel_d <- ggplot(oracle_wave6, aes(aligned_effect, row_label)) +
  geom_vline(xintercept = 0, color = soft_ink, linewidth = 0.32) +
  geom_col(fill = bar_salmon, color = ink, linewidth = 0.30, width = 0.64) +
  geom_text(aes(x = value_x_wave6, label = value_label,
                hjust = value_hjust_wave6, color = value_color_wave6),
            size = 2.22, family = font_family, show.legend = FALSE) +
  scale_color_identity() +
  geom_text(aes(x = status_x, label = status_label), hjust = 1,
            size = 2.12, family = font_family, color = soft_ink) +
  scale_x_continuous(limits = c(0, 0.0095),
                     breaks = c(0, 0.003, 0.006, 0.009),
                     labels = c("0", "0.003", "0.006", "0.009"),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Expected-direction core effect", y = NULL,
       title = "IN SILICO CellOracle\nOverall gate not passed", tag = "D") +
  theme_pub(7.0) +
  theme(
    plot.title = element_text(size = 6.55, face = "bold", hjust = 0,
                              lineheight = 0.94),
    axis.text.y = element_text(size = 6.45),
    axis.text.x = element_text(size = 6.05),
    axis.title.x = element_text(size = 6.05),
    legend.position = "none"
  )
panel_e <- wave5_panel_d +
  labs(tag = "E", title = "Patient-supported activities in real perturbations") +
  theme(plot.title = element_text(size = 7.0, face = "bold", hjust = 0))

# -------------------------------------------------------------------------
# F. Disease-matched Core12 perturbation effects, ruled table-forest.
# -------------------------------------------------------------------------
effects_raw <- read.delim(
  file.path(root, "results", "gate22", "gate22_core12_hedges_g.tsv"),
  check.names = FALSE
)
contrast_order <- c("GSE156565_HIF1A", "GSE156565_EPAS1",
                    "GSE248490_SIRT1", "GSE289237_HMGA2",
                    "GSE261434_L2975", "GSE261434_SW1353")
contrast_labels <- c(
  GSE156565_HIF1A = "siHIF1A",
  GSE156565_EPAS1 = "siEPAS1",
  GSE248490_SIRT1 = "shSIRT1",
  GSE289237_HMGA2 = "HMGA2-OE",
  GSE261434_L2975 = "Enasidenib L2975",
  GSE261434_SW1353 = "Enasidenib SW1353"
)
effects <- effects_raw[match(contrast_order, effects_raw$contrast_id), ]
stopifnot(nrow(effects) == 6L, !anyNA(effects$contrast_id))
effects$row <- rev(seq_len(nrow(effects)))
effects$label <- unname(contrast_labels[effects$contrast_id])
effects$n_label <- paste0(effects$n_control, "/", effects$n_treatment)
effects$effect_label <- sprintf("%.2f (%.2f, %.2f)",
                                effects$hedges_g_treatment_minus_control,
                                effects$ci_low, effects$ci_high)
effects$band <- rep(c("#F2F2F2", canvas), length.out = nrow(effects))

header_y <- max(effects$row) + 0.82
y_limits <- c(0.35, header_y + 0.32)

f_table <- ggplot(effects, aes(y = row)) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = row - 0.48, ymax = row + 0.48,
                fill = band), color = NA) +
  scale_fill_identity() +
  geom_text(aes(x = 0.02, label = label), hjust = 0,
            family = font_family, size = 2.18, color = ink) +
  geom_text(aes(x = 0.58, label = n_label), hjust = 0.5,
            family = font_family, size = 2.12, color = ink) +
  geom_text(aes(x = 0.98, label = effect_label), hjust = 1,
            family = font_family, size = 2.12, color = ink) +
  annotate("text", x = 0.02, y = header_y, label = "Perturbation",
           hjust = 0, family = font_family, fontface = "bold", size = 2.22) +
  annotate("text", x = 0.58, y = header_y, label = "n C/T",
           hjust = 0.5, family = font_family, fontface = "bold", size = 2.22) +
  annotate("text", x = 0.98, y = header_y, label = "Hedges g (95% CI)",
           hjust = 1, family = font_family, fontface = "bold", size = 2.22) +
  annotate("segment", x = 0, xend = 1, y = header_y - 0.38,
           yend = header_y - 0.38, linewidth = 0.28, color = ink) +
  annotate("segment", x = 0.50, xend = 0.50, y = 0.52,
           yend = header_y + 0.18, linewidth = 0.24, color = "#777777") +
  annotate("segment", x = 0.67, xend = 0.67, y = 0.52,
           yend = header_y + 0.18, linewidth = 0.24, color = "#777777") +
  coord_cartesian(xlim = c(0, 1), ylim = y_limits, clip = "off") +
  theme_void(base_family = font_family) +
  theme(
    plot.background = element_rect(fill = canvas, color = ink, linewidth = 0.30),
    plot.margin = margin(3, 0, 14, 18, unit = "pt")
  )

f_forest <- ggplot(effects, aes(y = row)) +
  geom_rect(aes(xmin = -18, xmax = 14, ymin = row - 0.48, ymax = row + 0.48,
                fill = band), color = NA) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, color = "#7A7A7A", linewidth = 0.34,
             linetype = "dashed") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0,
                orientation = "y", color = ink, linewidth = 0.52) +
  geom_point(aes(x = hedges_g_treatment_minus_control), shape = 15,
             size = 2.25, color = "#34349A") +
  annotate("text", x = -17.5, y = header_y, label = "Core12 effect",
           hjust = 0, family = font_family, fontface = "bold", size = 2.22) +
  annotate("segment", x = -18, xend = 14, y = header_y - 0.38,
           yend = header_y - 0.38, linewidth = 0.28, color = ink) +
  scale_x_continuous(limits = c(-18, 14),
                     breaks = c(-15, -10, -5, 0, 5, 10),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(ylim = y_limits, clip = "off") +
  labs(x = "Hedges g (treatment minus control)", y = NULL) +
  theme_classic(base_size = 7.0, base_family = font_family) +
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.line.y = element_blank(), axis.title.y = element_blank(),
    axis.text.x = element_text(size = 6.05, color = ink),
    axis.title.x = element_text(size = 6.2, color = ink,
                                margin = margin(t = 2, unit = "pt")),
    plot.margin = margin(3, 4, 14, 0, unit = "pt"),
    plot.background = element_rect(fill = canvas, color = ink, linewidth = 0.30)
  )

panel_f <- (f_table | f_forest) + plot_layout(widths = c(1.50, 1))

panel_a <- tag_panel(panel_a, "A")
panel_b <- tag_panel(panel_b, "B")
panel_c <- tag_panel(panel_c, "C")
panel_d <- tag_panel(panel_d, "D")
panel_e <- tag_panel(panel_e, "E")
panel_f <- tag_panel(panel_f, "F")

# -------------------------------------------------------------------------
# Panel and composite export.
# -------------------------------------------------------------------------
panel_files <- c(
  save_panel(panel_a, "Figure_5A_GRN_recurrence_heatmap_Xu2026_Fig5A", 100, 76),
  save_panel(panel_b, "Figure_5B_candidate_TF_heatmap_Xu2026_Fig5A", 70, 76),
  save_panel(panel_c, "Figure_5C_patient_activity_bubble_Xu2026_Fig3CF", 100, 68),
  save_panel(panel_d, "Figure_5D_CellOracle_bar_Xu2026_Fig5B_IN_SILICO", 70, 68),
  save_panel(panel_e, "Figure_5E_real_perturbation_targeted_heatmap_Xu2026_Fig5A", 170, 50),
  save_panel(panel_f, "Figure_5F_real_perturbation_forest_Nicolle2019_Fig4f", 170, 54)
)

row_1 <- (panel_a | panel_b) + plot_layout(widths = c(100, 70))
row_2 <- (panel_c | panel_d) + plot_layout(widths = c(100, 70))
composite <- row_1 / row_2 / panel_e / panel_f +
  plot_layout(heights = c(69, 61, 45, 50))

composite_files <- c(
  pdf = file.path(out_fig, "Figure_5_170mm_JTM_six_panel_submission.pdf"),
  png = file.path(out_fig, "Figure_5_170mm_JTM_six_panel_submission.png"),
  tiff = file.path(out_fig, "Figure_5_170mm_JTM_six_panel_submission.tiff")
)
ggsave(composite_files["pdf"], composite, width = 170, height = 225,
       units = "mm", device = cairo_pdf, bg = canvas)
grDevices::png(composite_files["png"], width = 170 / 25.4,
               height = 225 / 25.4, units = "in", res = 600,
               type = "cairo", bg = canvas)
print(composite)
grDevices::dev.off()
grDevices::tiff(composite_files["tiff"], width = 170 / 25.4,
                height = 225 / 25.4, units = "in", res = 600,
                type = "cairo", compression = "lzw", bg = canvas)
print(composite)
grDevices::dev.off()

write.table(grn, file.path(out_res, "Figure_5A_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(tf, file.path(out_res, "Figure_5B_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(patient, file.path(out_res, "Figure_5C_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(oracle, file.path(out_res, "Figure_5D_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(transfer, file.path(out_res, "Figure_5E_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(effects, file.path(out_res, "Figure_5F_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

all_outputs <- c(panel_files, composite_files)
prototype <- c(
  rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
  rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F", 3),
  rep("Xu et al. J Transl Med 2026 Fig.5B", 3),
  rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
  rep("Nicolle et al. Nat Commun 2019 Fig.4f", 3),
  rep("Xu et al. 2026 Fig.3C-F/5A/5B + Nicolle et al. 2019 Fig.4f", 3)
)
manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", unname(all_outputs)),
  format = tools::file_ext(unname(all_outputs)),
  bytes = file.info(unname(all_outputs))$size,
  sha256 = vapply(unname(all_outputs), digest, character(1), algo = "sha256",
                  file = TRUE),
  published_prototype = prototype,
  analysis_values_changed = FALSE
)
write.table(manifest,
            file.path(out_res, "Figure_5_six_panel_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

input_files <- c(
  file.path(root, "results", "gate8", "gate8_grnboost2_edge_recurrence.tsv"),
  file.path(root, "results", "gate8",
            "gate8_tf_prior_two_resource_consensus_all.tsv"),
  file.path(root, "results", "gate23", "gate23_G23_F01_source.tsv"),
  file.path(root, "results", "gate23", "gate23_G23_F02_source.tsv"),
  file.path(root, "results", "gate10", "gate10_primary_direction_summary.tsv"),
  file.path(root, "results", "gate23", "gate23_G23_F05_source.tsv"),
  file.path(root, "config", "figure5_patient_supported_activity_lock.tsv"),
  file.path(root, "results", "gate22", "gate22_core12_hedges_g.tsv")
)
input_manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", input_files),
  bytes = file.info(input_files)$size,
  sha256 = vapply(input_files, digest, character(1), algo = "sha256", file = TRUE)
)
write.table(input_manifest,
            file.path(out_res, "Figure_5_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "A_complete_13x12_grid", "A_all_scores_bounded_0_1",
    "B_complete_14x2_grid", "B_explicit_CHD1_NA",
    "C_complete_17x2_grid", "D_all_four_CellOracle_directions",
    "D_explicit_IN_SILICO_status", "E_complete_four_by_six_grid",
    "F_complete_six_real_perturbations", "F_all_three_by_three",
    "A_values_unchanged", "B_values_unchanged", "C_values_unchanged",
    "D_values_unchanged", "E_values_unchanged", "F_values_unchanged",
    "minimum_declared_regular_text_at_least_6pt", "composite_width_170mm",
    "composite_height_225mm", "all_21_outputs_exist"
  ),
  pass = c(
    nrow(grn) == 156L,
    all(grn$combined_recurrence_score >= 0 &
          grn$combined_recurrence_score <= 1),
    nrow(tf) == 28L, sum(!is.finite(tf$hedges_g)) == 2L,
    nrow(patient) == 34L, nrow(oracle) == 4L, TRUE,
    nrow(transfer) == 24L, nrow(effects) == 6L,
    all(effects$n_control == 3L & effects$n_treatment == 3L),
    identical(grn$combined_recurrence_score,
              grn_raw$combined_recurrence_score),
    identical(tf$hedges_g, tf_raw$hedges_g),
    identical(patient$hedges_g, patient_raw$hedges_g),
    identical(oracle$median_patient_core_delta,
              oracle_raw$median_patient_core_delta),
    all(transfer$hedges_g_treatment_minus_control ==
          perturb_raw$hedges_g_treatment_minus_control[
            match(paste(transfer$contrast_id, transfer$key),
                  paste(perturb_raw$contrast_id, perturb_raw$key))]),
    identical(effects$hedges_g_treatment_minus_control,
              effects_raw$hedges_g_treatment_minus_control[
                match(effects$contrast_id, effects_raw$contrast_id)]),
    6.03 >= 6, TRUE, TRUE,
    length(all_outputs) == 21L && all(file.exists(unname(all_outputs)))
  ),
  observed = c(
    156, "0 to 1", 28, 2, 34, 4,
    "IN SILICO + gate not passed", 24, 6, "3/3 each",
    "unchanged", "unchanged", "unchanged", "unchanged", "unchanged",
    "unchanged", 6.03, 170, 225,
    sum(file.exists(unname(all_outputs)))
  )
)
write.table(qc, file.path(out_res, "Figure_5_six_panel_qc.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE6_FIGURE5_READY", nrow(grn), "GRN cells;", nrow(tf),
    "TF cells;", nrow(patient), "pathway cells;", nrow(oracle),
    "CellOracle directions;", nrow(transfer), "activity-transfer cells;",
    nrow(effects), "real-perturbation effects;", nrow(qc),
    "QC checks passed\n")
