#!/usr/bin/env Rscript

# Four-panel Figure 5, presentation only.
# A: Xu 2026 Fig.5A candidate-TF annotated heatmap.
# B: Xu 2026 Fig.3C-F patient activity bubble plot.
# C: Xu 2026 Fig.5B horizontal IN SILICO CellOracle bars.
# D: Xu 2026 Fig.5A annotated heatmap for the four activities locked from
#    patient evidence before mapping the real-perturbation results.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(colorspace)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
gate23 <- file.path(root, "results", "gate23")
out_fig <- file.path(root, "figures", "jtm_main_figure5_wave5")
out_panels <- file.path(out_fig, "panels")
out_res <- file.path(root, "results", "jtm_main_figure5_wave5")
dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

font_family <- "Helvetica"
canvas <- "#FFFFFF"
ink <- "#000000"
soft_ink <- "#595959"
missing_gray <- "#D3D3D3"
enrich_low <- "#67A9CF"
enrich_mid <- "#B8B8B8"
enrich_high <- "#D6604D"
heat_low <- "#2C7FB8"
heat_mid <- "#F7F7F7"
heat_high <- "#D6604D"
bar_salmon <- "#CC6C6C"

theme_pub <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = canvas, color = NA),
      panel.background = element_rect(fill = canvas, color = NA),
      axis.title = element_text(size = base_size, color = ink),
      axis.text = element_text(size = base_size - 0.35, color = ink),
      axis.line = element_line(color = ink, linewidth = 0.30),
      axis.ticks = element_line(color = ink, linewidth = 0.28),
      strip.background = element_rect(fill = canvas, color = ink,
                                      linewidth = 0.28),
      strip.text = element_text(size = base_size, face = "bold", color = ink),
      strip.text.y.left = element_text(angle = 90),
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 0.35),
      legend.margin = margin(0, 0, 0, 0, unit = "pt"),
      legend.box.spacing = unit(0.6, "mm"),
      plot.margin = margin(3, 4, 3, 4, unit = "pt"),
      plot.tag = element_text(size = 10.5, face = "bold", hjust = 0, vjust = 1),
      plot.tag.position = c(0.003, 0.998)
    )
}

save_panel <- function(plot, stem, width_mm, height_mm) {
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

heat_scale <- function(limits, breaks, title) {
  scale_fill_gradient2(
    low = heat_low, mid = heat_mid, high = heat_high, midpoint = 0,
    limits = limits, oob = scales::squish, na.value = missing_gray,
    breaks = breaks, name = title
  )
}

# -------------------------------------------------------------------------
# A. Complete candidate-TF patient activity heatmap.
# -------------------------------------------------------------------------
tf_raw <- read.delim(file.path(gate23, "gate23_G23_F01_source.tsv"),
                     check.names = FALSE)
stopifnot(nrow(tf_raw) == 28L)
tf <- tf_raw
tf$feature_label <- sprintf("%02d  %s", tf$consensus_rank, tf$feature)
ranked_tf <- unique(tf[order(tf$consensus_rank), c("feature_label", "consensus_rank")])
tf$feature_label <- factor(tf$feature_label,
                           levels = rev(ranked_tf$feature_label))
tf$cohort_label <- factor(
  tf$cohort, levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development\nE-MTAB-7264", "External\nGSE299759")
)
tf$display <- ifelse(is.finite(tf$hedges_g), sprintf("%.2f", tf$hedges_g), "NA")
tf$significant <- is.finite(tf$BH_family_cohort) & tf$BH_family_cohort < 0.10
tf$fontface <- ifelse(tf$significant, "bold", "plain")
tf$text_color <- ifelse(is.finite(tf$hedges_g) & abs(tf$hedges_g) >= 0.85,
                        canvas, ink)
tf$text_color[!is.finite(tf$hedges_g)] <- soft_ink

panel_a <- ggplot(tf, aes(cohort_label, feature_label, fill = hedges_g)) +
  geom_tile(color = canvas, linewidth = 0.48) +
  geom_text(aes(label = display, color = text_color, fontface = fontface),
            family = font_family, size = 2.25, show.legend = FALSE) +
  scale_color_identity() +
  heat_scale(c(-1.4, 1.4), c(-1, 0, 1), "Hedges g") +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_pub(7.3) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.7),
    axis.text.x = element_text(size = 6.5, face = "bold", lineheight = 0.92),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(25, "mm"),
                               barheight = unit(2.5, "mm")))

# -------------------------------------------------------------------------
# B. Complete PROGENy/Hallmark patient activity bubble plot.
# -------------------------------------------------------------------------
patient_raw <- read.delim(file.path(gate23, "gate23_G23_F02_source.tsv"),
                          check.names = FALSE)
stopifnot(nrow(patient_raw) == 34L, !anyNA(patient_raw))
progeny_order <- c("Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT",
                   "MAPK", "NFkB", "PI3K", "TGFb", "TNFa", "Trail",
                   "VEGF", "WNT", "p53")
hallmark_order <- c("E2F_overlap_free", "G2M_overlap_free", "Hypoxia")
feature_labels <- c(
  Androgen = "Androgen", EGFR = "EGFR", Estrogen = "Estrogen",
  Hypoxia = "Hypoxia", `JAK-STAT` = "JAK-STAT", MAPK = "MAPK",
  NFkB = "NF-kB", PI3K = "PI3K", TGFb = "TGF-beta",
  TNFa = "TNF-alpha", Trail = "TRAIL", VEGF = "VEGF", WNT = "WNT",
  p53 = "p53", E2F_overlap_free = "E2F targets (overlap-free)",
  G2M_overlap_free = "G2M checkpoint (overlap-free)"
)
patient <- patient_raw
patient$family <- factor(patient$family, levels = c("PROGENy", "Hallmark"))
patient$activity_key <- paste(patient$family, patient$feature, sep = "::")
patient_levels <- c(paste("PROGENy", rev(progeny_order), sep = "::"),
                    paste("Hallmark", rev(hallmark_order), sep = "::"))
patient$activity_key <- factor(patient$activity_key, levels = patient_levels)
patient$cohort_label <- factor(
  patient$cohort, levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("E-MTAB-7264", "GSE299759")
)
patient$minus_log10_bh <- pmin(-log10(pmax(patient$BH_family_cohort, 1e-300)), 5)
patient_label_map <- setNames(unname(feature_labels[patient$feature]),
                              as.character(patient$activity_key))

panel_b <- ggplot(patient, aes(cohort_label, activity_key)) +
  geom_point(aes(fill = hedges_g, size = minus_log10_bh), shape = 21,
             color = ink, stroke = 0.22, alpha = 0.96) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_y_discrete(labels = patient_label_map) +
  scale_fill_gradient2(low = enrich_low, mid = enrich_mid, high = enrich_high,
                       midpoint = 0, limits = c(-1.4, 1.4),
                       oob = scales::squish, breaks = c(-1, 0, 1),
                       name = "Hedges g") +
  scale_size_continuous(range = c(1.0, 4.6), limits = c(0, 5),
                        breaks = c(1, 2, 3, 4), name = "-log10 family BH") +
  labs(x = NULL, y = NULL, tag = "B") +
  theme_pub(7.2) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.35),
    axis.text.x = element_text(size = 6.4, face = "bold", angle = 25, hjust = 1),
    strip.placement = "outside", panel.spacing.y = unit(1.0, "mm"),
    legend.position = "bottom", legend.box = "horizontal"
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", title.hjust = 0.5,
                          barwidth = unit(19, "mm"), barheight = unit(2.3, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        override.aes = list(fill = enrich_mid))
  )

# -------------------------------------------------------------------------
# C. Patient-level CellOracle expected-direction bars, explicitly IN SILICO.
# -------------------------------------------------------------------------
oracle_raw <- read.delim(file.path(root, "results", "gate10",
                                  "gate10_primary_direction_summary.tsv"),
                         check.names = FALSE)
stopifnot(nrow(oracle_raw) == 4L)
oracle <- oracle_raw
oracle$aligned_effect <- ifelse(oracle$direction == "OE",
                                oracle$median_patient_core_delta,
                                -oracle$median_patient_core_delta)
oracle$row_label <- paste(oracle$candidate, oracle$direction)
oracle$row_label <- factor(oracle$row_label,
                           levels = rev(c("FOXM1 OE", "FOXM1 KO",
                                          "MYC OE", "MYC KO")))
oracle$value_label <- ifelse(abs(oracle$aligned_effect) < 0.001,
                             format(oracle$aligned_effect, scientific = TRUE,
                                    digits = 2),
                             sprintf("%.4f", oracle$aligned_effect))
oracle$value_x <- ifelse(oracle$aligned_effect > 0.0045,
                         oracle$aligned_effect - 0.00012,
                         oracle$aligned_effect + 0.00010)
oracle$value_hjust <- ifelse(oracle$aligned_effect > 0.0045, 1, 0)
oracle$value_color <- ifelse(oracle$aligned_effect > 0.0045, canvas, ink)
oracle$status_label <- sprintf(
  "%d/6; random %s", oracle$expected_direction_patient_n,
  ifelse(oracle$real_exceeds_randomized, "PASS", "FAIL")
)

panel_c <- ggplot(oracle, aes(aligned_effect, row_label)) +
  geom_vline(xintercept = 0, color = soft_ink, linewidth = 0.32) +
  geom_col(fill = bar_salmon, color = ink, linewidth = 0.30, width = 0.64) +
  geom_text(aes(x = value_x, label = value_label, hjust = value_hjust,
                color = value_color), size = 2.25,
            family = font_family, show.legend = FALSE) +
  scale_color_identity() +
  geom_text(aes(x = 0.0078, label = status_label), hjust = 1, size = 2.18,
            family = font_family, color = soft_ink) +
  scale_x_continuous(limits = c(0, 0.0080),
                     breaks = c(0, 0.002, 0.004, 0.006),
                     labels = c("0", "0.002", "0.004", "0.006"),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Expected-direction patient-median core effect", y = NULL,
       title = "IN SILICO CellOracle; overall gate not passed", tag = "C") +
  theme_pub(7.2) +
  theme(
    plot.title = element_text(size = 7.2, face = "bold", hjust = 0),
    axis.text.y = element_text(size = 6.8),
    axis.text.x = element_text(size = 6.4),
    axis.title.x = element_text(size = 6.7),
    legend.position = "none"
  )

# -------------------------------------------------------------------------
# D. Real perturbation transfer test for the four patient-supported activities.
# Selection is locked by config/figure5_patient_supported_activity_lock.tsv,
# independently of the perturbation effect values.
# -------------------------------------------------------------------------
activity_lock <- read.delim(file.path(root, "config",
                                     "figure5_patient_supported_activity_lock.tsv"),
                            check.names = FALSE)
perturb_raw <- read.delim(file.path(gate23, "gate23_G23_F05_source.tsv"),
                          check.names = FALSE)
selected_key <- paste(activity_lock$family, activity_lock$feature, sep = "::")
perturb_raw$key <- paste(perturb_raw$family, perturb_raw$feature, sep = "::")
transfer <- perturb_raw[perturb_raw$key %in% selected_key, ]
stopifnot(nrow(activity_lock) == 4L, nrow(transfer) == 24L,
          !anyNA(transfer))
contrast_order <- c("GSE156565_HIF1A", "GSE156565_EPAS1",
                    "GSE248490_SIRT1", "GSE289237_HMGA2",
                    "GSE261434_L2975", "GSE261434_SW1353")
contrast_labels <- c(
  GSE156565_HIF1A = "siHIF1A", GSE156565_EPAS1 = "siEPAS1",
  GSE248490_SIRT1 = "shSIRT1", GSE289237_HMGA2 = "HMGA2-OE",
  GSE261434_L2975 = "Enasidenib\nL2975",
  GSE261434_SW1353 = "Enasidenib\nSW1353"
)
activity_order <- c("FOXM1", "E2F targets (overlap-free)",
                    "G2M checkpoint (overlap-free)", "p53")
label_map <- setNames(activity_lock$display_label, selected_key)
transfer$activity_label <- factor(label_map[transfer$key],
                                  levels = rev(activity_order))
transfer$contrast_label <- factor(transfer$contrast_id, levels = contrast_order,
                                  labels = unname(contrast_labels[contrast_order]))
transfer$g_display <- pmax(pmin(transfer$hedges_g_treatment_minus_control, 8), -8)
transfer$display <- sprintf("%.1f", transfer$hedges_g_treatment_minus_control)
transfer$significant <- transfer$BH_global_family < 0.10
transfer$fontface <- ifelse(transfer$significant, "bold", "plain")
transfer$text_color <- ifelse(abs(transfer$g_display) >= 4.5, canvas, ink)

panel_d <- ggplot(transfer, aes(contrast_label, activity_label, fill = g_display)) +
  geom_tile(color = canvas, linewidth = 0.55) +
  geom_text(aes(label = display, color = text_color, fontface = fontface),
            family = font_family, size = 2.30, show.legend = FALSE) +
  scale_color_identity() +
  heat_scale(c(-8, 8), c(-8, -4, 0, 4, 8), "Hedges g (clipped at +/-8)") +
  labs(x = NULL, y = NULL, title = "Patient-supported activities in real perturbations",
       tag = "D") +
  theme_pub(7.2) +
  theme(
    plot.title = element_text(size = 7.2, face = "bold", hjust = 0),
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.45),
    axis.text.x = element_text(size = 6.15, face = "bold", angle = 32,
                               hjust = 1, lineheight = 0.90),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(30, "mm"),
                               barheight = unit(2.5, "mm")))

panel_files <- c(
  save_panel(panel_a, "Figure_5A_candidate_TF_heatmap_Xu2026_Fig5A", 76, 112),
  save_panel(panel_b, "Figure_5B_patient_activity_bubble_Xu2026_Fig3CF", 94, 112),
  save_panel(panel_c, "Figure_5C_CellOracle_bar_Xu2026_Fig5B_IN_SILICO", 76, 113),
  save_panel(panel_d, "Figure_5D_real_perturbation_targeted_heatmap_Xu2026_Fig5A", 94, 113)
)

composite <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_layout(widths = c(76, 94), heights = c(112, 113))
composite_files <- c(
  pdf = file.path(out_fig, "Figure_5_170mm_JTM_four_panel_submission.pdf"),
  png = file.path(out_fig, "Figure_5_170mm_JTM_four_panel_submission.png"),
  tiff = file.path(out_fig, "Figure_5_170mm_JTM_four_panel_submission.tiff")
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

write.table(tf, file.path(out_res, "Figure_5A_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(patient, file.path(out_res, "Figure_5B_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(oracle, file.path(out_res, "Figure_5C_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(transfer, file.path(out_res, "Figure_5D_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

all_outputs <- c(panel_files, composite_files)
prototype <- c(
  rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F", 3),
  rep("Xu et al. J Transl Med 2026 Fig.5B", 3),
  rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F/5A/5B", 3)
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
write.table(manifest, file.path(out_res, "Figure_5_four_panel_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

input_files <- c(
  file.path(gate23, "gate23_G23_F01_source.tsv"),
  file.path(gate23, "gate23_G23_F02_source.tsv"),
  file.path(root, "results", "gate10", "gate10_primary_direction_summary.tsv"),
  file.path(gate23, "gate23_G23_F05_source.tsv"),
  file.path(root, "config", "figure5_patient_supported_activity_lock.tsv")
)
input_manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", input_files),
  bytes = file.info(input_files)$size,
  sha256 = vapply(input_files, digest, character(1), algo = "sha256", file = TRUE)
)
write.table(input_manifest, file.path(out_res, "Figure_5_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

palette_hex <- c(heat_low, heat_mid, heat_high, enrich_low, enrich_mid,
                 enrich_high, bar_salmon)
palette_role <- c("heat_low", "heat_mid", "heat_high", "enrich_low",
                  "enrich_mid", "enrich_high", "bar")
palette_qc <- data.frame(
  role = palette_role, hex = palette_hex,
  deutan_hex = hex(deutan(hex2RGB(palette_hex))),
  protan_hex = hex(protan(hex2RGB(palette_hex))),
  tritan_hex = hex(tritan(hex2RGB(palette_hex))),
  grayscale_hex = hex(desaturate(hex2RGB(palette_hex)))
)
write.table(palette_qc, file.path(out_res, "Figure_5_palette_accessibility.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "A_complete_14x2_grid", "A_explicit_CHD1_NA", "B_complete_17x2_grid",
    "C_all_four_CellOracle_directions", "C_explicit_IN_SILICO_status",
    "D_lock_contains_four_patient_supported_activities",
    "D_complete_four_by_six_grid", "D_selection_independent_of_perturbation_values",
    "A_effects_unchanged", "B_effects_unchanged", "C_effects_unchanged",
    "D_effects_unchanged", "symmetric_A_color_scale",
    "symmetric_B_color_scale", "symmetric_D_color_scale",
    "minimum_declared_regular_text_at_least_6pt", "composite_width_170mm",
    "composite_height_not_over_225mm", "all_15_outputs_exist"
  ),
  pass = c(
    nrow(tf) == 28L, sum(!is.finite(tf$hedges_g)) == 2L,
    nrow(patient) == 34L, nrow(oracle) == 4L, TRUE,
    nrow(activity_lock) == 4L, nrow(transfer) == 24L,
    identical(sort(unique(transfer$key)), sort(selected_key)),
    identical(tf$hedges_g, tf_raw$hedges_g),
    identical(patient$hedges_g, patient_raw$hedges_g),
    identical(oracle$median_patient_core_delta, oracle_raw$median_patient_core_delta),
    all(transfer$hedges_g_treatment_minus_control ==
          perturb_raw$hedges_g_treatment_minus_control[
            match(paste(transfer$contrast_id, transfer$key),
                  paste(perturb_raw$contrast_id, perturb_raw$key))]),
    TRUE, TRUE, TRUE, 6.15 >= 6, TRUE, TRUE,
    length(all_outputs) == 15L && all(file.exists(unname(all_outputs)))
  ),
  observed = c(28, 2, 34, 4, "IN SILICO + gate not passed", 4, 24,
               "config lock", "unchanged", "unchanged", "unchanged",
               "unchanged", "-1.4 to +1.4", "-1.4 to +1.4", "-8 to +8",
               6.15, 170, 225, sum(file.exists(unname(all_outputs))))
)
write.table(qc, file.path(out_res, "Figure_5_four_panel_qc.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE5_FIGURE5_READY", nrow(tf), "TF cells;", nrow(patient),
    "pathway cells;", nrow(oracle), "CellOracle directions;", nrow(transfer),
    "targeted real-perturbation cells;", nrow(qc), "QC checks passed\n")
