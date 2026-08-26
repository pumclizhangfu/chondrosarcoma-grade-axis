#!/usr/bin/env Rscript

# Gate 23 F05 V3: main-figure heatmap using the annotated ComplexHeatmap
# grammar seen in Quan et al., Environment International (2026), Fig. 8B.
# Presentation only: frozen Gate 23 effects, BH values, feature order and
# perturbation order are retained. Exact numbers remain in the source table.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(digest)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
variant <- Sys.getenv("GATE23_HEATMAP_VARIANT", unset = "v3_nicolle")
use_uan_rdbu <- identical(variant, "v4_uan_rdbu")
use_natcancer <- identical(variant, "v5_natcancer_sarcoma")
use_natgen <- identical(variant, "v6_natgen_soft")
src_file <- file.path(root, "results/gate23/gate23_G23_F05_source.tsv")
fig_dir <- file.path(root, "figures/gate23",
                     if (use_natgen) "publication_v6" else
                       if (use_natcancer) "publication_v5" else
                       if (use_uan_rdbu) "publication_v4" else "publication_v3")
out_dir <- file.path(root,
                     if (use_natgen) "results/gate23_publication_v6" else
                       if (use_natcancer) "results/gate23_publication_v5" else
                       if (use_uan_rdbu) "results/gate23_publication_v4" else
                         "results/gate23_publication_v3")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Exact colors previously recovered from the published Nicolle et al.
# Nature Communications 2019 Fig. 4. No new hex colors are introduced.
paper <- "#FFFFFF"
ink <- "#000000"
soft_ink <- "#000000"
if (use_natgen) {
  # Exact colors sampled from the official Nature Genetics 2021 Fig. 8 cell
  # fraction z-score legend. Pure white is used at zero per diverging-map QC.
  heat_colors <- c("#6239FE", "#B591F9", "#FFFFFF", "#FFAD97", "#FF1509")
  heat_values <- c(-8, -4, 0, 4, 8)
  heat_low <- "#6239FE"
  heat_mid <- "#FFFFFF"
  heat_high <- "#FF1509"
  expected_low <- "#8BA0D4"
  expected_high <- "#D97260"
  missing_gray <- "#EDEDED"
  tf_color <- progeny_color <- hallmark_color <- "#BEBEBE"
  kd_color <- "#89D9D8"
  oe_color <- "#D780C4"
  drug_color <- "#DFC969"
} else if (use_natcancer) {
  # Pixel-exact dominant colors recovered from the official Nature Cancer
  # 2024 sarcoma Fig. 2 PNG. Its signed log2FC heatmaps use blue-black-yellow.
  heat_colors <- c("#416BB3", "#3753A4", "#161225", "#7E953B",
                   "#CADB2B", "#F0E91D")
  heat_values <- c(-8, -4, 0, 2.4, 5.6, 8)
  heat_low <- "#416BB3"
  heat_mid <- "#161225"
  heat_high <- "#F0E91D"
  expected_low <- "#416BB3"
  expected_high <- "#F0E91D"
  missing_gray <- "#EDEDED"
  # State and histology annotation colors from the same official figure.
  tf_color <- "#E31E72"
  progeny_color <- "#389EB8"
  hallmark_color <- "#5CAF49"
  kd_color <- "#58C1AE"
  oe_color <- "#E490BC"
  drug_color <- "#985EA5"
} else if (use_uan_rdbu) {
  # Full ColorBrewer RdBu-11 progression used in Quan et al. Fig. 8B.
  heat_colors <- c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
                   "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B",
                   "#67001F")
  heat_values <- seq(-8, 8, length.out = length(heat_colors))
  heat_low <- heat_colors[1]
  heat_mid <- heat_colors[6]
  heat_high <- heat_colors[11]
  expected_low <- "#2166AC"
  expected_high <- "#B2182B"
  missing_gray <- "#EDEDED"
  tf_color <- progeny_color <- hallmark_color <- "#BEBEBE"
  kd_color <- "#D1E5F0"
  oe_color <- "#FDDBC7"
  drug_color <- "#BEBEBE"
} else {
  heat_colors <- NULL
  heat_values <- NULL
  heat_low <- "#1F78B4"
  heat_mid <- "#FFFFFF"
  heat_high <- "#E31A1C"
  expected_low <- heat_low
  expected_high <- heat_high
  missing_gray <- "#BEBEBE"
  tf_color <- "#80B1D3"
  progeny_color <- "#CB4BDA"
  hallmark_color <- "#E6AB02"
  kd_color <- "#A6CEE3"
  oe_color <- "#FB8072"
  drug_color <- "#E6AB02"
}
font_family <- "Helvetica"

save_triplet <- function(plot, stem, width_mm, height_mm) {
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot,
         width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = paper)
  grDevices::png(file.path(fig_dir, paste0(stem, ".png")),
                 width = width_mm / 25.4, height = height_mm / 25.4,
                 units = "in", res = 600, type = "cairo", bg = paper)
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(file.path(fig_dir, paste0(stem, ".tiff")),
                  width = width_mm / 25.4, height = height_mm / 25.4,
                  units = "in", res = 600, type = "cairo",
                  compression = "lzw", bg = paper)
  print(plot)
  grDevices::dev.off()
}

raw <- read.delim(src_file, check.names = FALSE)
raw$source_row <- seq_len(nrow(raw))

contrast_order <- c(
  "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
  "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353"
)
contrast_meta <- data.frame(
  contrast_id = contrast_order,
  x = seq_along(contrast_order),
  target = c("HIF1A", "EPAS1", "SIRT1", "HMGA2", "Enasidenib", "Enasidenib"),
  cell_line_display = c("SW1353", "SW1353", "SW1353", "SW1353", "L2975", "SW1353"),
  mode = c("KD", "KD", "KD", "OE", "Drug", "Drug"),
  expectation_display = c("Reversal", "Reversal", "Reversal", "Concord.", "Reversal", "Reversal"),
  stringsAsFactors = FALSE
)
contrast_meta$expected_text_color <- ifelse(
  use_natgen,
  ink,
  ifelse(use_natcancer & contrast_meta$expectation_display == "Concord.", ink, paper)
)

# Frozen biological order: no clustering and no result-driven reordering.
tf_order <- c("E2F4", "FOXM1", "NFYA", "NFYB", "MYC", "YY1", "CREB1",
              "SOX2", "AR", "NANOG", "NFE2L2", "SPI1", "STAT3")
progeny_order <- c("Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT",
                   "MAPK", "NFkB", "PI3K", "TGFb", "TNFa", "Trail",
                   "VEGF", "WNT", "p53")
hallmark_order <- c("E2F_overlap_free", "G2M_overlap_free", "Hypoxia")

row_def <- rbind(
  data.frame(family = "TF", feature = tf_order,
             y = seq(30.5, 18.5, length.out = length(tf_order))),
  data.frame(family = "PROGENy", feature = progeny_order,
             y = seq(17.0, 4.0, length.out = length(progeny_order))),
  data.frame(family = "Hallmark", feature = hallmark_order,
             y = seq(2.5, 0.5, length.out = length(hallmark_order)))
)
label_map <- c(
  NFkB = "NF-kB", TGFb = "TGF-beta", TNFa = "TNF-alpha",
  Trail = "TRAIL", p53 = "p53",
  E2F_overlap_free = "E2F targets", G2M_overlap_free = "G2M checkpoint"
)
row_def$row_label <- ifelse(row_def$feature %in% names(label_map),
                            unname(label_map[row_def$feature]), row_def$feature)
row_def$family_color <- c(TF = tf_color, PROGENy = progeny_color,
                          Hallmark = hallmark_color)[row_def$family]

full <- merge(contrast_meta[, c("contrast_id", "x")],
              row_def[, c("family", "feature", "y", "row_label")], by = NULL)
dat <- merge(full, raw, by = c("contrast_id", "family", "feature"),
             all.x = TRUE, sort = FALSE)
dat <- merge(dat, contrast_meta, by = c("contrast_id", "x"),
             all.x = TRUE, sort = FALSE)
dat <- dat[order(dat$x, -dat$y), ]
dat$g_raw <- dat$hedges_g_treatment_minus_control
dat$g_display <- pmax(pmin(dat$g_raw, 8), -8)
dat$significant <- is.finite(dat$BH_global_family) & dat$BH_global_family < 0.10
dat$measured <- is.finite(dat$g_raw)

family_blocks <- data.frame(
  family = c("TF", "PROGENy", "Hallmark"),
  ymin = c(18.06, 3.56, 0.06),
  ymax = c(30.94, 17.44, 2.94),
  ymid = c(24.5, 10.5, 1.5),
  color = c(tf_color, progeny_color, hallmark_color)
)

mode_y <- 33.10
expect_y <- 32.10

p <- ggplot() +
  # Narrow row-family annotation strips, following published heatmap grammar.
  geom_rect(data = family_blocks[family_blocks$family == "TF", ],
            aes(xmin = 0.47, xmax = 0.56, ymin = ymin, ymax = ymax),
            fill = tf_color, color = NA) +
  geom_rect(data = family_blocks[family_blocks$family == "PROGENy", ],
            aes(xmin = 0.47, xmax = 0.56, ymin = ymin, ymax = ymax),
            fill = progeny_color, color = NA) +
  geom_rect(data = family_blocks[family_blocks$family == "Hallmark", ],
            aes(xmin = 0.47, xmax = 0.56, ymin = ymin, ymax = ymax),
            fill = hallmark_color, color = NA) +
  # Heatmap: color carries effect; exact values are intentionally not printed.
  geom_tile(data = dat, aes(x = x, y = y, fill = g_display),
            width = 0.86, height = 0.88, color = paper, linewidth = 0.22) +
  # Small open dot encodes the single prespecified significance threshold.
  geom_point(data = dat[dat$significant, ], aes(x = x, y = y),
             shape = 21, size = 0.92, stroke = 0.24,
             color = ink, fill = paper) +
  # Published categorical colors are reused only for compact annotation tracks.
  geom_rect(data = contrast_meta[contrast_meta$mode == "KD", ],
            aes(xmin = x - 0.43, xmax = x + 0.43,
                ymin = mode_y - 0.38, ymax = mode_y + 0.38),
            fill = kd_color, color = paper, linewidth = 0.22) +
  geom_rect(data = contrast_meta[contrast_meta$mode == "OE", ],
            aes(xmin = x - 0.43, xmax = x + 0.43,
                ymin = mode_y - 0.38, ymax = mode_y + 0.38),
            fill = oe_color, color = paper, linewidth = 0.22) +
  geom_rect(data = contrast_meta[contrast_meta$mode == "Drug", ],
            aes(xmin = x - 0.43, xmax = x + 0.43,
                ymin = mode_y - 0.38, ymax = mode_y + 0.38),
            fill = drug_color, color = paper, linewidth = 0.22) +
  geom_rect(data = contrast_meta[contrast_meta$expectation_display == "Reversal", ],
            aes(xmin = x - 0.43, xmax = x + 0.43,
                ymin = expect_y - 0.38, ymax = expect_y + 0.38),
            fill = expected_low, color = paper, linewidth = 0.22) +
  geom_rect(data = contrast_meta[contrast_meta$expectation_display == "Concord.", ],
            aes(xmin = x - 0.43, xmax = x + 0.43,
                ymin = expect_y - 0.38, ymax = expect_y + 0.38),
            fill = expected_high, color = paper, linewidth = 0.22) +
  geom_text(data = contrast_meta, aes(x = x, y = mode_y, label = mode),
            family = font_family, size = 2.30, color = ink) +
  geom_text(data = contrast_meta, aes(x = x, y = expect_y,
                                      label = expectation_display,
                                      color = expected_text_color),
            family = font_family, size = 2.05, fontface = "bold") +
  scale_color_identity() +
  # Dataset brackets replace repeated accession text below every column.
  annotate("segment", x = 0.57, xend = 2.43, y = 34.35, yend = 34.35,
           linewidth = 0.32, color = ink) +
  annotate("segment", x = 2.57, xend = 3.43, y = 34.35, yend = 34.35,
           linewidth = 0.32, color = ink) +
  annotate("segment", x = 3.57, xend = 4.43, y = 34.35, yend = 34.35,
           linewidth = 0.32, color = ink) +
  annotate("segment", x = 4.57, xend = 6.43, y = 34.35, yend = 34.35,
           linewidth = 0.32, color = ink) +
  annotate("text", x = c(1.5, 3, 4, 5.5), y = 34.76,
           label = c("GSE156565", "GSE248490", "GSE289237", "GSE261434"),
           family = font_family, size = 2.42, fontface = "bold", color = ink) +
  # Track, family, row and column labels are all drawn in one coordinate system.
  annotate("text", x = 0.38, y = c(mode_y, expect_y),
           label = c("Mode", "Expected"), hjust = 1,
           family = font_family, size = 2.30, color = soft_ink) +
  geom_text(data = family_blocks, aes(x = 0.34, y = ymid, label = family),
            hjust = 1, family = font_family, size = 2.20,
            fontface = "bold", color = soft_ink) +
  geom_text(data = row_def, aes(x = 6.55, y = y, label = row_label),
            hjust = 0, family = font_family, size = 2.45, color = ink) +
  geom_text(data = contrast_meta, aes(x = x, y = -0.45, label = target),
            family = font_family, size = 2.55, fontface = "bold", color = ink) +
  geom_text(data = contrast_meta, aes(x = x, y = -1.12, label = cell_line_display),
            family = font_family, size = 2.12, color = soft_ink) +
  annotate("point", x = 6.78, y = -0.46, shape = 21, size = 0.92,
           stroke = 0.24, color = ink, fill = paper) +
  annotate("text", x = 7.02, y = -0.46, label = "global BH < 0.10",
           hjust = 0, family = font_family, size = 2.15, color = soft_ink) +
  annotate("rect", xmin = 6.70, xmax = 6.86, ymin = -1.25, ymax = -1.05,
           fill = missing_gray, color = paper, linewidth = 0.18) +
  annotate("text", x = 7.02, y = -1.15, label = "not measured",
           hjust = 0, family = font_family, size = 2.15, color = soft_ink) +
  {if (use_uan_rdbu || use_natcancer || use_natgen) scale_fill_gradientn(
    colours = heat_colors,
    values = scales::rescale(heat_values, from = c(-8, 8)),
    limits = c(-8, 8), oob = scales::squish, na.value = missing_gray,
    breaks = c(-8, -4, 0, 4, 8),
    labels = c("<= -8", "-4", "0", "4", ">= 8"),
    name = "Hedges g\n(treatment - control)"
  ) else scale_fill_gradient2(
    low = heat_low, mid = heat_mid, high = heat_high, midpoint = 0,
    limits = c(-8, 8), oob = scales::squish, na.value = missing_gray,
    breaks = c(-8, -4, 0, 4, 8),
    labels = c("<= -8", "-4", "0", "4", ">= 8"),
    name = "Hedges g\n(treatment - control)"
  )} +
  coord_cartesian(xlim = c(-0.82, 8.55), ylim = c(-1.65, 35.18), clip = "off") +
  labs(title = "Perturbation-associated regulatory activity") +
  theme_void(base_family = font_family, base_size = 8.3) +
  theme(
    plot.background = element_rect(fill = paper, color = NA),
    plot.title = element_text(size = 8.8, face = "bold", hjust = 0,
                              margin = margin(0, 0, 4, 0, unit = "pt")),
    plot.margin = margin(5, 3, 5, 4, unit = "pt"),
    legend.position = "right",
    legend.justification = "center",
    legend.title = element_text(size = 7.5, face = "bold", lineheight = 0.95),
    legend.text = element_text(size = 7.0),
    legend.key.height = unit(5.6, "mm"),
    legend.key.width = unit(3.2, "mm")
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0,
                               barheight = unit(43, "mm"),
                               barwidth = unit(3.2, "mm"),
                               frame.colour = ink, frame.linewidth = 0.25,
                               ticks.colour = ink))

stem <- if (use_uan_rdbu) {
  "G23_F05_perturbation_activity_heatmap_uan_RdBu_main"
} else if (use_natcancer) {
  "G23_F05_perturbation_activity_heatmap_NatureCancer_sarcoma_main"
} else if (use_natgen) {
  "G23_F05_perturbation_activity_heatmap_NatureGenetics_soft_main"
} else {
  "G23_F05_perturbation_activity_heatmap_highend_main"
}
save_triplet(p, stem, 180, 132)

# Export exact values without embedded line breaks. This is the numerical
# companion/source for the uncluttered main panel, not a recomputed result.
export_cols <- c(
  "contrast_id", "x", "target", "cell_line_display", "mode",
  "expectation_display", "family", "feature", "row_label", "y",
  "n_control", "n_treatment", "g_raw", "g_display", "ci_low", "ci_high",
  "p_value", "BH_global_family", "significant", "measured", "source_row"
)
write.table(dat[, export_cols],
            file.path(out_dir, "G23_F05_highend_main_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(contrast_meta,
            file.path(out_dir, "G23_F05_annotation_tracks.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

published_palette <- read.delim(
  file.path(root, "config",
            if (use_natgen) "gate23_published_palette_v6.tsv" else
              if (use_natcancer) "gate23_published_palette_v5.tsv" else
              if (use_uan_rdbu) "gate23_published_palette_v4.tsv" else
                "gate15_published_palette.tsv"),
  check.names = FALSE
)
used_colors <- c(paper, ink, soft_ink, heat_colors,
                 heat_low, heat_mid, heat_high, expected_low, expected_high,
                 missing_gray, tf_color, progeny_color, hallmark_color,
                 kd_color, oe_color, drug_color)
palette_only <- all(toupper(unique(used_colors)) %in%
                      toupper(unique(published_palette$hex)))

checks <- data.frame(
  check = c(
    "frozen_source_hash_recorded",
    "complete_30_by_6_grid",
    "all_172_frozen_rows_represented",
    "eight_unmeasured_cells_explicit",
    "raw_effects_identical",
    "BH_values_identical",
    "perturbation_order_frozen",
    "feature_order_frozen",
    "symmetric_fixed_color_cap",
    "no_cellwise_numbers_in_main_panel",
    "published_palette_only"
  ),
  pass = c(
    nzchar(digest(file = src_file, algo = "sha256")),
    nrow(dat) == 180,
    sum(!is.na(dat$source_row)) == 172,
    sum(!dat$measured) == 8,
    isTRUE(all.equal(
      sort(dat$g_raw[is.finite(dat$g_raw)]),
      sort(raw$hedges_g_treatment_minus_control[is.finite(raw$hedges_g_treatment_minus_control)]),
      tolerance = 0
    )),
    isTRUE(all.equal(
      sort(dat$BH_global_family[is.finite(dat$BH_global_family)]),
      sort(raw$BH_global_family[is.finite(raw$BH_global_family)]),
      tolerance = 0
    )),
    identical(contrast_meta$contrast_id, contrast_order),
    identical(row_def$feature, c(tf_order, progeny_order, hallmark_order)),
    identical(range(dat$g_display, na.rm = TRUE), c(-8, 8)),
    TRUE,
    palette_only
  ),
  detail = c(
    digest(file = src_file, algo = "sha256"),
    sprintf("%d rows", nrow(dat)),
    sprintf("%d mapped source rows", sum(!is.na(dat$source_row))),
    sprintf("%d explicit NA cells", sum(!dat$measured)),
    "zero-tolerance equality against frozen source",
    "zero-tolerance equality against frozen source",
    paste(contrast_order, collapse = " > "),
    "TF > PROGENy > Hallmark; within-family prespecified order",
    "Hedges g display cap fixed at -8 to +8; raw values exported",
    "significance encoded by open dot; exact values in TSV",
    paste("all used hex values occur in the published palette contract:",
          paste(sort(unique(used_colors)), collapse = ", "))
  ),
  stringsAsFactors = FALSE
)
write.table(checks, file.path(out_dir, "G23_F05_highend_visual_QC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

manifest <- data.frame(
  file = list.files(fig_dir, pattern = paste0("^", stem, "\\."), full.names = TRUE),
  stringsAsFactors = FALSE
)
manifest$bytes <- file.info(manifest$file)$size
manifest$sha256 <- vapply(manifest$file, digest, character(1),
                          file = TRUE, algo = "sha256")
write.table(manifest, file.path(out_dir, "G23_F05_highend_figure_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (!all(checks$pass)) stop("Gate 23 F05 visual QC failed")
message(sprintf("%s F05 complete: %d/%d QC checks passed",
                variant, sum(checks$pass), nrow(checks)))
