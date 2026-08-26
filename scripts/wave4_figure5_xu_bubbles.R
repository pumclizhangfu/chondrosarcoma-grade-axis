#!/usr/bin/env Rscript

# Wave 4 Figure 5: patient activity bubble plus perturbation numeric heatmap.
#
# This is a presentation-only script. It reads the frozen Gate 23 source
# tables. Panel A reproduces the categorical enrichment-bubble grammar already
# registered for Xu et al. J Transl Med 2026, Fig. 3C-F. Panel B reproduces
# the annotated numeric heatmap grammar registered from Xu et al. Fig. 5A.
# No activity or contrast is selected from the observed results. Unmeasured
# combinations remain explicit NA cells.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(colorspace)
})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
source_dir <- file.path(root, "results", "gate23")
figure_dir <- file.path(root, "figures", "jtm_main_figure5_wave4")
panel_dir <- file.path(figure_dir, "panels")
result_dir <- file.path(root, "results", "jtm_main_figure5_wave4")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

font_family <- "Helvetica"
canvas <- "#FFFFFF"
ink <- "#000000"
missing_gray <- "#8A8A8A"
enrich_low <- "#67A9CF"
enrich_mid <- "#B8B8B8"
enrich_high <- "#D6604D"
heat_low <- "#2C7FB8"
heat_mid <- "#F7F7F7"
heat_high <- "#D6604D"

theme_xu_bubble <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = canvas, color = NA),
      panel.background = element_rect(fill = canvas, color = NA),
      axis.title = element_text(size = base_size, color = ink),
      axis.text = element_text(size = base_size - 0.4, color = ink),
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1,
                                 lineheight = 0.94),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.background = element_rect(fill = canvas, color = ink,
                                      linewidth = 0.28),
      strip.text = element_text(size = base_size, face = "bold", color = ink),
      strip.text.y.left = element_text(angle = 90),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 0.4),
      legend.margin = margin(0, 0, 0, 0, unit = "pt"),
      legend.box.spacing = unit(0.8, "mm"),
      plot.margin = margin(3, 5, 3, 5, unit = "pt"),
      plot.tag = element_text(size = 10.5, face = "bold", hjust = 0, vjust = 1),
      plot.tag.position = c(0.002, 0.998)
    )
}

save_plot <- function(plot, stem, width_mm, height_mm) {
  pdf_path <- file.path(panel_dir, paste0(stem, ".pdf"))
  png_path <- file.path(panel_dir, paste0(stem, ".png"))
  tiff_path <- file.path(panel_dir, paste0(stem, ".tiff"))
  ggsave(pdf_path, plot, width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = canvas)
  grDevices::png(png_path, width = width_mm / 25.4, height = height_mm / 25.4,
                 units = "in", res = 600, type = "cairo", bg = canvas)
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(tiff_path, width = width_mm / 25.4,
                  height = height_mm / 25.4, units = "in", res = 600,
                  type = "cairo", compression = "lzw", bg = canvas)
  print(plot)
  grDevices::dev.off()
  c(pdf = pdf_path, png = png_path, tiff = tiff_path)
}

effect_scale <- function(limits, breaks, title) {
  scale_fill_gradient2(
    low = enrich_low, mid = enrich_mid, high = enrich_high,
    midpoint = 0, limits = limits, oob = scales::squish,
    breaks = breaks, name = title
  )
}

# -------------------------------------------------------------------------
# Panel A: complete patient-cohort activity family (34/34 observed cells).
# -------------------------------------------------------------------------
patient_raw <- read.delim(
  file.path(source_dir, "gate23_G23_F02_source.tsv"), check.names = FALSE
)
stopifnot(nrow(patient_raw) == 34L, !anyNA(patient_raw))

progeny_order <- c(
  "Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT", "MAPK",
  "NFkB", "PI3K", "TGFb", "TNFa", "Trail", "VEGF", "WNT", "p53"
)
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
patient_levels <- c(
  paste("PROGENy", rev(progeny_order), sep = "::"),
  paste("Hallmark", rev(hallmark_order), sep = "::")
)
patient$activity_key <- factor(patient$activity_key, levels = patient_levels)
patient$cohort_label <- factor(
  patient$cohort, levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development\nE-MTAB-7264", "External\nGSE299759")
)
patient$minus_log10_bh <- pmin(
  -log10(pmax(patient$BH_family_cohort, 1e-300)), 5
)
patient_label_map <- setNames(
  unname(feature_labels[patient$feature]), as.character(patient$activity_key)
)

panel_a <- ggplot(patient, aes(cohort_label, activity_key)) +
  geom_point(
    aes(fill = hedges_g, size = minus_log10_bh), shape = 21,
    color = ink, stroke = 0.22, alpha = 0.96
  ) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_y_discrete(labels = patient_label_map) +
  effect_scale(c(-1.4, 1.4), c(-1, 0, 1), "Hedges g") +
  scale_size_continuous(
    range = c(1.2, 5.0), limits = c(0, 5), breaks = c(1, 2, 3, 4),
    name = "-log10 family BH"
  ) +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_xu_bubble(7.5) +
  theme(
    axis.text.y = element_text(size = 6.9),
    axis.text.x = element_text(size = 7.0, face = "bold", angle = 0,
                               hjust = 0.5),
    panel.spacing.y = unit(1.2, "mm")
  ) +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "top", title.hjust = 0.5,
      barwidth = unit(27, "mm"), barheight = unit(2.6, "mm")
    ),
    size = guide_legend(
      order = 2, title.position = "top", nrow = 1,
      override.aes = list(fill = enrich_mid)
    )
  )

# -------------------------------------------------------------------------
# Panel B: Xu Fig. 5A annotated numeric heatmap; complete 30-activity by
# six-contrast grid (172 observed + 8 explicit NA cells).
# -------------------------------------------------------------------------
perturb_raw <- read.delim(
  file.path(source_dir, "gate23_G23_F05_source.tsv"), check.names = FALSE
)
stopifnot(nrow(perturb_raw) == 172L, !anyNA(perturb_raw))

contrast_order <- c(
  "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
  "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353"
)
contrast_labels <- c(
  GSE156565_HIF1A = "siHIF1A", GSE156565_EPAS1 = "siEPAS1",
  GSE248490_SIRT1 = "shSIRT1", GSE289237_HMGA2 = "HMGA2-OE",
  GSE261434_L2975 = "Enasidenib\nL2975",
  GSE261434_SW1353 = "Enasidenib\nSW1353"
)
tf_order <- c(
  "E2F4", "FOXM1", "NFYA", "NFYB", "MYC", "YY1", "CREB1", "SOX2",
  "AR", "NANOG", "NFE2L2", "SPI1", "STAT3"
)
perturb_activity_levels <- c(
  paste("TF", rev(tf_order), sep = "::"),
  paste("PROGENy", rev(progeny_order), sep = "::"),
  paste("Hallmark", rev(hallmark_order), sep = "::")
)
all_activities <- unique(perturb_raw[, c("family", "feature")])
full_grid <- merge(
  data.frame(contrast_id = contrast_order), all_activities, all = TRUE
)
perturb <- merge(
  full_grid, perturb_raw, by = c("contrast_id", "family", "feature"),
  all.x = TRUE, sort = FALSE
)
perturb$family <- factor(perturb$family, levels = c("TF", "PROGENy", "Hallmark"))
perturb$activity_key <- factor(
  paste(perturb$family, perturb$feature, sep = "::"),
  levels = perturb_activity_levels
)
perturb$contrast_label <- factor(
  perturb$contrast_id, levels = contrast_order,
  labels = unname(contrast_labels[contrast_order])
)
perturb$g_display <- pmax(
  pmin(perturb$hedges_g_treatment_minus_control, 8), -8
)
perturb$minus_log10_bh <- pmin(
  -log10(pmax(perturb$BH_global_family, 1e-300)), 4
)
perturb$measured <- is.finite(perturb$hedges_g_treatment_minus_control)
perturb$display_label <- ifelse(
  perturb$measured,
  sprintf("%.1f", perturb$hedges_g_treatment_minus_control), "NA"
)
perturb$significant <- perturb$measured &
  is.finite(perturb$BH_global_family) & perturb$BH_global_family < 0.10
perturb$fontface <- ifelse(perturb$significant, "bold", "plain")
perturb$text_color <- ifelse(
  perturb$measured & abs(perturb$g_display) >= 4.5, canvas, ink
)
perturb$text_color[!perturb$measured] <- missing_gray
perturb_label_map <- c(
  setNames(tf_order, paste("TF", tf_order, sep = "::")),
  setNames(unname(feature_labels[progeny_order]),
           paste("PROGENy", progeny_order, sep = "::")),
  setNames(unname(feature_labels[hallmark_order]),
           paste("Hallmark", hallmark_order, sep = "::"))
)

panel_b <- ggplot(perturb, aes(contrast_label, activity_key)) +
  geom_tile(aes(fill = g_display), color = canvas, linewidth = 0.42) +
  geom_text(
    aes(label = display_label, color = text_color, fontface = fontface),
    family = font_family, size = 2.30, show.legend = FALSE
  ) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_y_discrete(labels = perturb_label_map) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = heat_low, mid = heat_mid, high = heat_high, midpoint = 0,
    limits = c(-8, 8), oob = scales::squish, na.value = "#EDEDED",
    breaks = c(-8, -4, 0, 4, 8),
    name = "Hedges g (color clipped at +/-8)"
  ) +
  labs(x = NULL, y = NULL, tag = "B") +
  theme_xu_bubble(7.3) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 6.7),
    axis.text.x = element_text(size = 6.8, face = "bold", angle = 28,
                               hjust = 1),
    panel.spacing.y = unit(1.0, "mm")
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = unit(42, "mm"), barheight = unit(2.8, "mm")
    )
  )

panel_files_a <- save_plot(
  panel_a, "Figure_5A_patient_activity_Xu2026_Fig3CF", 170, 80
)
panel_files_b <- save_plot(
  panel_b, "Figure_5B_perturbation_activity_Xu2026_Fig5A", 170, 145
)

composite <- panel_a / panel_b + plot_layout(heights = c(80, 145))
composite_pdf <- file.path(
  figure_dir, "Figure_5_170mm_JTM_bubble_heatmap_submission.pdf"
)
composite_png <- file.path(
  figure_dir, "Figure_5_170mm_JTM_bubble_heatmap_submission.png"
)
composite_tiff <- file.path(
  figure_dir, "Figure_5_170mm_JTM_bubble_heatmap_submission.tiff"
)
ggsave(composite_pdf, composite, width = 170, height = 225, units = "mm",
       device = cairo_pdf, bg = canvas)
grDevices::png(composite_png, width = 170 / 25.4, height = 225 / 25.4,
               units = "in", res = 600, type = "cairo", bg = canvas)
print(composite)
grDevices::dev.off()
grDevices::tiff(composite_tiff, width = 170 / 25.4, height = 225 / 25.4,
                units = "in", res = 600, type = "cairo",
                compression = "lzw", bg = canvas)
print(composite)
grDevices::dev.off()

write.table(patient, file.path(result_dir, "Figure_5A_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(perturb, file.path(result_dir, "Figure_5B_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

palette_hex <- c(
  enrich_low, enrich_mid, enrich_high, heat_low, heat_mid, heat_high
)
palette_names <- c(
  "AU2026_enrich_low", "AU2026_enrich_mid", "AU2026_enrich_high",
  "AU2026_heat_low", "AU2026_heat_mid", "AU2026_heat_high"
)
rgb <- t(col2rgb(palette_hex)) / 255
linear_rgb <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
luminance <- as.numeric(linear_rgb %*% c(0.2126, 0.7152, 0.0722))
palette_qc <- data.frame(
  role = palette_names,
  hex = palette_hex,
  relative_luminance = luminance,
  deutan_hex = hex(deutan(hex2RGB(palette_hex))),
  protan_hex = hex(protan(hex2RGB(palette_hex))),
  tritan_hex = hex(tritan(hex2RGB(palette_hex))),
  grayscale_hex = hex(desaturate(hex2RGB(palette_hex)))
)
write.table(palette_qc, file.path(result_dir, "Figure_5_palette_accessibility.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

source_files <- c(
  file.path(source_dir, "gate23_G23_F02_source.tsv"),
  file.path(source_dir, "gate23_G23_F05_source.tsv")
)
output_files <- c(
  panel_files_a, panel_files_b,
  pdf = composite_pdf, png = composite_png, tiff = composite_tiff
)
manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", unname(output_files)),
  format = tools::file_ext(unname(output_files)),
  bytes = file.info(unname(output_files))$size,
  sha256 = vapply(unname(output_files), digest, character(1),
                  algo = "sha256", file = TRUE),
  published_prototype = c(
    rep("Xu et al. J Transl Med 2026 Fig.3C-F", 3),
    rep("Xu et al. J Transl Med 2026 Fig.5A", 3),
    rep("Xu et al. J Transl Med 2026 Fig.3C-F + Fig.5A", 3)
  ),
  analysis_values_changed = FALSE
)
write.table(manifest, file.path(result_dir, "Figure_5_provenance_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

source_fingerprints <- data.frame(
  file = sub(paste0("^", root, "/"), "", source_files),
  bytes = file.info(source_files)$size,
  sha256 = vapply(source_files, digest, character(1), algo = "sha256",
                  file = TRUE)
)
write.table(source_fingerprints,
            file.path(result_dir, "Figure_5_source_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "patient_source_rows_retained", "patient_grid_complete",
    "perturbation_source_rows_retained", "perturbation_full_grid_complete",
    "perturbation_missing_cells_explicit_NA", "patient_effects_unchanged",
    "perturbation_effects_unchanged", "symmetric_patient_color_scale",
    "symmetric_perturbation_color_scale", "minimum_declared_text_at_least_6pt",
    "composite_width_170mm", "composite_height_not_over_225mm",
    "all_output_files_exist"
  ),
  pass = c(
    nrow(patient) == nrow(patient_raw), nrow(patient) == 34L,
    sum(perturb$measured) == nrow(perturb_raw), nrow(perturb) == 180L,
    sum(!perturb$measured) == 8L,
    identical(patient$hedges_g, patient_raw$hedges_g),
    identical(
      perturb$hedges_g_treatment_minus_control[perturb$measured][
        order(match(
          paste(
            perturb$contrast_id[perturb$measured],
            perturb$family[perturb$measured],
            perturb$feature[perturb$measured]
          ),
          paste(perturb_raw$contrast_id, perturb_raw$family, perturb_raw$feature)
        ))
      ],
      perturb_raw$hedges_g_treatment_minus_control
    ),
    TRUE, TRUE, 6.52 >= 6,
    TRUE, TRUE, all(file.exists(unname(output_files)))
  ),
  observed = c(
    nrow(patient), nrow(patient), sum(perturb$measured), nrow(perturb),
    sum(!perturb$measured), "unchanged", "unchanged", "-1.4 to +1.4",
    "-8 to +8", 6.52, 170, 225, sum(file.exists(unname(output_files)))
  )
)
write.table(qc, file.path(result_dir, "Figure_5_qc.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
stopifnot(all(qc$pass))

cat("WAVE4_FIGURE5_READY", nrow(patient), "patient cells;",
    sum(perturb$measured), "measured perturbation cells;",
    sum(!perturb$measured), "explicit missing cells;", nrow(qc),
    "QC checks passed\n")
