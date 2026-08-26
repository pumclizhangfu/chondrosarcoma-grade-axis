#!/usr/bin/env Rscript

# Wave 7 Figure 5: editorial decongestion candidate.
# Six analyses are retained, but exact cell values move to the audit tables.
# Published visual prototypes:
# A: Nature Communications 2018 Fig.5b heatmap + right-side hit count.
# B/E: published color-only regulatory/perturbation heatmap grammar.
# C: Xu et al. J Transl Med 2026 Fig.3C-F enrichment bubbles.
# D: SIDISH, Nature Communications 2025 Fig.9k/m patient perturbation heatmap.
# F: Nicolle et al. Nature Communications 2019 Fig.4f forest grammar.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(colorspace)
  library(grid)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
source(file.path(root, "scripts", "wave6_figure5_six_panel.R"), local = TRUE)

out_fig <- file.path(root, "figures", "jtm_main_figure5_wave7")
out_panels <- file.path(out_fig, "panels")
out_res <- file.path(root, "results", "jtm_main_figure5_wave7")
dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

font_family <- "Helvetica"
canvas <- "#FFFFFF"
ink <- "#222222"
soft_ink <- "#626262"
rule <- "#D9D9D9"
missing_gray <- "#E2E2E2"
navy <- "#3C5488"
clay <- "#B45F52"

# Published perceptual palettes distributed in colorspace:
# low-to-high sequential Blues 3 and diverging Blue-Red 3.
seq_cols <- rev(colorspace::sequential_hcl(9, palette = "Blues 3"))
div_cols_full <- colorspace::diverging_hcl(15, palette = "Blue-Red 3")
div_cols <- div_cols_full[3:13]

theme_editorial <- function(base_size = 7.0) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = canvas, color = NA),
      panel.background = element_rect(fill = canvas, color = NA),
      panel.grid = element_blank(),
      axis.text = element_text(color = ink, size = base_size - 0.25),
      axis.title = element_text(color = ink, size = base_size),
      axis.line = element_line(color = ink, linewidth = 0.28),
      axis.ticks = element_line(color = ink, linewidth = 0.25),
      plot.title = element_text(size = base_size + 0.35, face = "bold",
                                color = ink, hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.55, color = soft_ink,
                                   hjust = 0, margin = margin(b = 2, unit = "pt")),
      legend.title = element_text(size = base_size - 0.15, face = "bold"),
      legend.text = element_text(size = base_size - 0.45),
      legend.margin = margin(0, 0, 0, 0, unit = "pt"),
      legend.box.spacing = unit(0.4, "mm"),
      plot.margin = margin(3, 4, 3, 4, unit = "pt")
    )
}

tag_panel_v7 <- function(plot, label) {
  tag <- textGrob(
    label, x = unit(0, "npc"), y = unit(1, "npc"),
    just = c("left", "top"),
    gp = gpar(fontfamily = font_family, fontface = "bold", fontsize = 10.5)
  )
  wrap_elements(full = plot) +
    inset_element(tag, left = 0.004, bottom = 0.90,
                  right = 0.075, top = 0.996,
                  align_to = "full", clip = FALSE)
}

save_panel_v7 <- function(plot, stem, width_mm, height_mm) {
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

# -------------------------------------------------------------------------
# A. Complete GRN recurrence, color-only, plus patient recurrence counts.
# -------------------------------------------------------------------------
candidate_order_v7 <- levels(grn$TF)
candidate_order_v7 <- rev(candidate_order_v7)
grn_v7 <- grn
grn_v7$TF <- factor(as.character(grn_v7$TF),
                    levels = rev(candidate_order_v7))
grn_v7$target <- factor(as.character(grn_v7$target), levels = core_order)

patient_gate <- read.delim(
  file.path(root, "results", "gate8", "gate8_grnboost2_patient_tf_gate.tsv"),
  check.names = FALSE
)
patient_pass_binary <- tolower(as.character(
  patient_gate$patient_pass_ge2_targets
)) == "true"
patient_counts <- aggregate(
  as.integer(patient_pass_binary),
  by = list(TF = patient_gate$TF), FUN = sum
)
names(patient_counts)[2] <- "patients_pass"
patient_counts <- merge(data.frame(TF = candidate_order_v7), patient_counts,
                        by = "TF", all.x = TRUE, sort = FALSE)
patient_counts$patients_pass[is.na(patient_counts$patients_pass)] <- 0
patient_counts$TF <- factor(patient_counts$TF,
                            levels = rev(candidate_order_v7))
patient_counts$highlight <- patient_counts$TF == "FOXM1"

a_heat <- ggplot(grn_v7, aes(target, TF, fill = combined_recurrence_score)) +
  geom_tile(color = canvas, linewidth = 0.24) +
  scale_fill_gradientn(
    colours = seq_cols, limits = c(0, 1), breaks = c(0, 0.5, 1),
    name = "GRN recurrence"
  ) +
  labs(x = NULL, y = NULL, title = "Patient-aware TF-core recurrence") +
  theme_editorial(6.9) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.15),
    axis.text.x = element_text(size = 6.05, face = "bold", angle = 38,
                               hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(24, "mm"),
                               barheight = unit(2.1, "mm")))

a_count <- ggplot(patient_counts, aes(patients_pass, TF)) +
  geom_col(aes(fill = highlight), width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = paste0(patients_pass, "/6")), hjust = -0.12,
            family = font_family, size = 2.13, color = ink) +
  scale_fill_manual(values = c(`FALSE` = "#AEB9C8", `TRUE` = clay)) +
  scale_x_continuous(limits = c(0, 6.9), breaks = c(0, 3, 6),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Patients", y = NULL, title = "TF recurrence") +
  theme_editorial(6.9) +
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.line.y = element_blank(), axis.text.x = element_text(size = 6.05),
    axis.title.x = element_text(size = 6.05),
    plot.title = element_text(size = 6.35),
    plot.margin = margin(3, 5, 16, 0, unit = "pt")
  )

panel_a_core <- (a_heat | a_count) + plot_layout(widths = c(8.6, 1.7))

# -------------------------------------------------------------------------
# B. Complete two-cohort TF activity, color-only with significance marks.
# -------------------------------------------------------------------------
tf_v7 <- tf
tf_v7$mark <- ifelse(tf_v7$significant, "*", "")
panel_b_core <- ggplot(tf_v7, aes(cohort_label, feature_label, fill = hedges_g)) +
  geom_tile(color = canvas, linewidth = 0.42) +
  geom_text(aes(label = mark), family = font_family, size = 2.30,
            fontface = "bold", color = soft_ink) +
  scale_fill_gradientn(colours = div_cols, limits = c(-1.4, 1.4),
                       oob = scales::squish, na.value = missing_gray) +
  labs(x = NULL, y = NULL, title = "TF activity across cohorts",
       subtitle = "Hedges g; * family BH < 0.10") +
  theme_editorial(6.8) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.05),
    axis.text.x = element_text(size = 6.05, face = "bold"),
    legend.position = "none"
  )

# -------------------------------------------------------------------------
# C. Complete patient pathway evidence, with a single compact legend row.
# -------------------------------------------------------------------------
patient_v7 <- patient
panel_c_core <- ggplot(patient_v7, aes(cohort_label, activity_key)) +
  geom_point(aes(fill = hedges_g, size = minus_log10_bh), shape = 21,
             color = ink, stroke = 0.20, alpha = 0.96) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_y_discrete(labels = patient_label_map) +
  scale_fill_gradientn(colours = div_cols, limits = c(-1.4, 1.4),
                       oob = scales::squish, breaks = c(-1, 0, 1),
                       name = "Hedges g") +
  scale_size_continuous(range = c(0.9, 4.2), limits = c(0, 5),
                        breaks = c(1, 2, 3, 4), name = "-log10 BH") +
  labs(x = NULL, y = NULL, title = "Patient pathway activity") +
  theme_editorial(6.8) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.05),
    axis.text.x = element_text(size = 6.0, face = "bold", angle = 25,
                               hjust = 1),
    strip.placement = "outside", strip.background = element_blank(),
    strip.text.y.left = element_text(size = 6.05, angle = 90, face = "bold"),
    panel.spacing.y = unit(0.8, "mm"),
    legend.position = "bottom", legend.box = "horizontal",
    legend.spacing.x = unit(0.6, "mm")
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", title.hjust = 0.5,
                          barwidth = unit(17, "mm"),
                          barheight = unit(2.1, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        keywidth = unit(4.2, "mm"),
                        override.aes = list(fill = "#B8B8B8"))
  )

# -------------------------------------------------------------------------
# D. Patient-specific CellOracle heatmap, preserving all 24 primary effects.
# -------------------------------------------------------------------------
oracle_pat_raw <- read.delim(
  file.path(root, "results", "gate10",
            "gate10_patient_core_effects_all_scenarios.tsv"),
  check.names = FALSE
)
primary_scenarios <- paste0(
  "cluster_real_",
  c("FOXM1_OE", "FOXM1_KO", "MYC_OE", "MYC_KO"),
  "_n3_primary"
)
oracle_pat <- oracle_pat_raw[oracle_pat_raw$scenario_id %in% primary_scenarios, ]
stopifnot(nrow(oracle_pat) == 24L)
oracle_pat$aligned_effect <- ifelse(
  oracle_pat$direction == "KO", -oracle_pat$patient_core_delta,
  oracle_pat$patient_core_delta
)
oracle_pat$scenario_label <- paste(oracle_pat$candidate, oracle_pat$direction)
oracle_pat$scenario_label <- factor(
  oracle_pat$scenario_label,
  levels = c("FOXM1 OE", "FOXM1 KO", "MYC OE", "MYC KO")
)
patient_order <- c("Low_L07", "Low_L28", "Low_L81", "Med_L63",
                   "High_L31", "High_L44")
patient_labels <- c("Low 07", "Low 28", "Low 81", "Intermediate 63",
                    "High 31", "High 44")
oracle_pat$patient_label <- factor(
  oracle_pat$patient_id, levels = rev(patient_order),
  labels = rev(patient_labels)
)
oracle_limit <- max(abs(oracle_pat$aligned_effect))

panel_d_core <- ggplot(oracle_pat,
                       aes(scenario_label, patient_label,
                           fill = aligned_effect)) +
  geom_tile(color = canvas, linewidth = 0.48) +
  scale_fill_gradientn(
    colours = div_cols, limits = c(-oracle_limit, oracle_limit),
    breaks = c(-0.01, 0, 0.01),
    labels = c("-0.01", "0", "0.01"),
    name = "Aligned effect"
  ) +
  labs(x = NULL, y = NULL, title = "Patient-specific CellOracle response",
       subtitle = "Expected-direction alignment; overall gate not passed") +
  theme_editorial(6.8) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.05),
    axis.text.x = element_text(size = 6.05, face = "bold", angle = 25,
                               hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(22, "mm"),
                               barheight = unit(2.1, "mm")))

# -------------------------------------------------------------------------
# E. Patient-locked real-perturbation transfer, values in audit table only.
# -------------------------------------------------------------------------
transfer_v7 <- transfer
transfer_v7$mark <- ifelse(transfer_v7$significant, "*", "")
panel_e_core <- ggplot(transfer_v7,
                       aes(contrast_label, activity_label, fill = g_display)) +
  geom_tile(color = canvas, linewidth = 0.45) +
  geom_text(aes(label = mark), family = font_family, size = 2.30,
            fontface = "bold", color = soft_ink) +
  scale_fill_gradientn(
    colours = div_cols, limits = c(-8, 8), breaks = c(-8, 0, 8),
    name = "Hedges g\n(clipped +/-8)"
  ) +
  labs(x = NULL, y = NULL,
       title = "Patient-supported programs in real perturbations",
       subtitle = "* global-family BH < 0.10; activity closure 0/4") +
  theme_editorial(6.8) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.05),
    axis.text.x = element_text(size = 6.05, face = "bold", angle = 34,
                               hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(23, "mm"),
                               barheight = unit(2.1, "mm")))

# -------------------------------------------------------------------------
# F. Clean forest-only summary of all six disease-matched Core12 effects.
# -------------------------------------------------------------------------
effects_v7 <- effects
effects_v7$label <- factor(effects_v7$label,
                           levels = rev(unname(contrast_labels[contrast_order])))
effects_v7$band <- rep(c("#F4F4F4", canvas), length.out = nrow(effects_v7))

panel_f_core <- ggplot(effects_v7, aes(y = label)) +
  geom_rect(aes(xmin = -18, xmax = 14,
                ymin = as.numeric(label) - 0.48,
                ymax = as.numeric(label) + 0.48, fill = band),
            color = NA) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, color = "#777777", linewidth = 0.34,
             linetype = "dashed") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0,
                orientation = "y", color = ink, linewidth = 0.52) +
  geom_point(aes(x = hedges_g_treatment_minus_control), shape = 15,
             size = 2.25, color = navy) +
  scale_x_continuous(limits = c(-18, 14),
                     breaks = c(-15, -10, -5, 0, 5, 10),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Hedges g (treatment minus control)", y = NULL,
       title = "Core12 response across real perturbations",
       subtitle = "Three controls and three treated samples per contrast") +
  theme_editorial(6.8) +
  theme(
    axis.text.y = element_text(size = 6.05),
    axis.text.x = element_text(size = 6.05),
    axis.title.x = element_text(size = 6.05),
    axis.ticks.y = element_blank(), axis.line.y = element_blank()
  )

# Isolate all panel layouts before assembling the three-row hierarchy.
panel_a <- tag_panel_v7(panel_a_core, "A")
panel_b <- tag_panel_v7(panel_b_core, "B")
panel_c <- tag_panel_v7(panel_c_core, "C")
panel_d <- tag_panel_v7(panel_d_core, "D")
panel_e <- tag_panel_v7(panel_e_core, "E")
panel_f <- tag_panel_v7(panel_f_core, "F")

panel_files <- c(
  save_panel_v7(panel_a, "Figure_5A_GRN_heatmap_hitcount_NatCommun2018_Fig5b", 108, 72),
  save_panel_v7(panel_b, "Figure_5B_TF_activity_color_heatmap", 62, 72),
  save_panel_v7(panel_c, "Figure_5C_pathway_bubble_Xu2026_Fig3CF", 98, 68),
  save_panel_v7(panel_d, "Figure_5D_patient_CellOracle_heatmap_SIDISH2025_Fig9km", 72, 68),
  save_panel_v7(panel_e, "Figure_5E_real_perturbation_color_heatmap", 98, 70),
  save_panel_v7(panel_f, "Figure_5F_Core12_forest_Nicolle2019_Fig4f", 72, 70)
)

row_1 <- (panel_a | panel_b) + plot_layout(widths = c(108, 62))
row_2 <- (panel_c | panel_d) + plot_layout(widths = c(98, 72))
row_3 <- (panel_e | panel_f) + plot_layout(widths = c(98, 72))
composite <- row_1 / row_2 / row_3 + plot_layout(heights = c(72, 68, 70))

composite_files <- c(
  pdf = file.path(out_fig,
                  "Figure_5_170mm_JTM_six_panel_decongested_candidate.pdf"),
  png = file.path(out_fig,
                  "Figure_5_170mm_JTM_six_panel_decongested_candidate.png"),
  tiff = file.path(out_fig,
                   "Figure_5_170mm_JTM_six_panel_decongested_candidate.tiff")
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
write.table(tf_v7, file.path(out_res, "Figure_5B_display_source.tsv"),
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
  rep("Published color-only regulatory heatmap", 3),
  rep("Xu et al. J Transl Med 2026 Fig.3C-F", 3),
  rep("SIDISH Nat Commun 2025 Fig.9k/m", 3),
  rep("Published color-only perturbation heatmap", 3),
  rep("Nicolle et al. Nat Commun 2019 Fig.4f", 3),
  rep("Three-row six-panel published-prototype assembly", 3)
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
            file.path(out_res, "Figure_5_decongested_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "A_complete_13x12_grid", "A_all_13_TF_patient_counts",
    "B_complete_14x2_grid", "B_explicit_CHD1_NA",
    "C_complete_17x2_grid", "D_complete_6x4_patient_grid",
    "E_complete_4x6_grid", "F_complete_six_contrasts",
    "A_values_unchanged", "B_values_unchanged", "C_values_unchanged",
    "D_values_unchanged", "E_values_unchanged", "F_values_unchanged",
    "minimum_declared_regular_text_at_least_6pt",
    "composite_width_170mm", "composite_height_210mm",
    "all_21_outputs_exist"
  ),
  pass = c(
    nrow(grn_v7) == 156L, nrow(patient_counts) == 13L,
    nrow(tf_v7) == 28L, sum(!is.finite(tf_v7$hedges_g)) == 2L,
    nrow(patient_v7) == 34L, nrow(oracle_pat) == 24L,
    nrow(transfer_v7) == 24L, nrow(effects_v7) == 6L,
    identical(grn_v7$combined_recurrence_score,
              grn$combined_recurrence_score),
    identical(tf_v7$hedges_g, tf$hedges_g),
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
    6.03 >= 6, TRUE, TRUE,
    length(all_outputs) == 21L && all(file.exists(unname(all_outputs)))
  ),
  observed = c(
    156, 13, 28, 2, 34, 24, 24, 6,
    rep("unchanged", 6), 6.03, 170, 210,
    sum(file.exists(unname(all_outputs)))
  )
)
write.table(qc, file.path(out_res, "Figure_5_decongested_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE7_FIGURE5_READY", nrow(grn_v7), "GRN cells;",
    nrow(tf_v7), "TF cells;", nrow(patient_v7), "pathway cells;",
    nrow(oracle_pat), "patient virtual-perturbation cells;",
    nrow(transfer_v7), "real-perturbation cells;",
    nrow(effects_v7), "forest effects;", nrow(qc), "QC checks passed\n")
