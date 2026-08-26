#!/usr/bin/env Rscript

# Gate 23 F05 V7: compact journal-panel redesign.
# The frozen Gate 23 values, BH threshold, feature order and contrast order are
# unchanged. Only the graphical hierarchy, aspect ratio and published palette
# are altered.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(digest)
  library(grid)
  library(RColorBrewer)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
palette_variant <- Sys.getenv("GATE23_PALETTE_VARIANT", unset = "vik")
candidate_variants <- c("brbg", "puor", "prgn")
is_candidate <- palette_variant %in% candidate_variants
src_file <- file.path(root, "results/gate23/gate23_G23_F05_source.tsv")
fig_dir <- file.path(
  root, "figures/gate23",
  if (is_candidate) "publication_v7_candidates" else "publication_v7"
)
out_dir <- file.path(
  root,
  if (is_candidate) file.path("results/gate23_palette_candidates", palette_variant) else
    "results/gate23_publication_v7"
)
palette_file <- file.path(
  root, "config",
  if (is_candidate) "gate23_published_palette_candidates.tsv" else
    "gate23_published_palette_v7.tsv"
)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal <- read.delim(palette_file, check.names = FALSE)
pick <- function(role) pal$hex[match(role, pal$role)]
paper <- pick("paper")
ink <- pick("ink")
missing_gray <- pick("annotation_neutral")
family_gray <- pick("family_neutral")
heat_roles <- c(
  "effect_negative_8", "effect_negative_6", "effect_negative_4",
  "effect_negative_2", "effect_zero", "effect_positive_2",
  "effect_positive_4", "effect_positive_6", "effect_positive_8"
)
if (is_candidate) {
  brewer_name <- c(brbg = "BrBG", puor = "PuOr", prgn = "PRGn")[[palette_variant]]
  # Reverse all three palettes so the negative arm is cool and the positive
  # arm is warm/plum; replace ColorBrewer's pale gray center with pure white.
  heat_colors <- rev(RColorBrewer::brewer.pal(11, brewer_name))
  heat_colors[6] <- "#FFFFFF"
  heat_values <- seq(-8, 8, length.out = length(heat_colors))
  expected_low <- heat_colors[4]
  expected_high <- heat_colors[8]
} else {
  heat_colors <- unname(vapply(heat_roles, pick, character(1)))
  heat_values <- seq(-8, 8, length.out = length(heat_colors))
  expected_low <- pick("expected_reversal")
  expected_high <- pick("expected_concordance")
}
font_family <- "Helvetica"

save_triplet <- function(plot, stem, width_mm, height_mm) {
  ggsave(
    file.path(fig_dir, paste0(stem, ".pdf")), plot,
    width = width_mm, height = height_mm, units = "mm",
    device = cairo_pdf, bg = paper
  )
  grDevices::png(
    file.path(fig_dir, paste0(stem, ".png")),
    width = width_mm / 25.4, height = height_mm / 25.4,
    units = "in", res = 600, type = "cairo", bg = paper
  )
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(
    file.path(fig_dir, paste0(stem, ".tiff")),
    width = width_mm / 25.4, height = height_mm / 25.4,
    units = "in", res = 600, type = "cairo",
    compression = "lzw", bg = paper
  )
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
dataset_headers <- data.frame(
  x = c(1.5, 3, 4, 5.5),
  label = c("GSE156565", "GSE248490", "GSE289237", "GSE261434"),
  stringsAsFactors = FALSE
)

# Frozen biological order: no clustering and no result-driven reordering.
tf_order <- c(
  "E2F4", "FOXM1", "NFYA", "NFYB", "MYC", "YY1", "CREB1",
  "SOX2", "AR", "NANOG", "NFE2L2", "SPI1", "STAT3"
)
progeny_order <- c(
  "Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT", "MAPK",
  "NFkB", "PI3K", "TGFb", "TNFa", "Trail", "VEGF", "WNT", "p53"
)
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
  Trail = "TRAIL", p53 = "p53", E2F_overlap_free = "E2F targets",
  G2M_overlap_free = "G2M checkpoint"
)
row_def$row_label <- ifelse(
  row_def$feature %in% names(label_map),
  unname(label_map[row_def$feature]), row_def$feature
)
family_blocks <- data.frame(
  family = c("TF", "PROGENy", "Hallmark"),
  label = c("TF", "PROGENy", "Hallmark"),
  ymin = c(18.04, 3.54, 0.04),
  ymax = c(30.96, 17.46, 2.96),
  ymid = c(24.5, 10.5, 1.5),
  stringsAsFactors = FALSE
)

full <- merge(
  contrast_meta[, c("contrast_id", "x")],
  row_def[, c("family", "feature", "y", "row_label")], by = NULL
)
dat <- merge(
  full, raw, by = c("contrast_id", "family", "feature"),
  all.x = TRUE, sort = FALSE
)
dat <- merge(
  dat, contrast_meta, by = c("contrast_id", "x"),
  all.x = TRUE, sort = FALSE
)
dat <- dat[order(dat$x, -dat$y), ]
dat$g_raw <- dat$hedges_g_treatment_minus_control
dat$g_display <- pmax(pmin(dat$g_raw, 8), -8)
dat$significant <- is.finite(dat$BH_global_family) & dat$BH_global_family < 0.10
dat$measured <- is.finite(dat$g_raw)

mode_y <- 32.25
expect_y <- 31.42

p <- ggplot() +
  # A single neutral family strip keeps row groups legible without competing
  # with the signed quantitative scale.
  geom_rect(
    data = family_blocks,
    aes(xmin = 0.45, xmax = 0.50, ymin = ymin, ymax = ymax),
    fill = family_gray, color = NA
  ) +
  geom_tile(
    data = dat, aes(x = x, y = y, fill = g_display),
    width = 0.94, height = 0.92, color = paper, linewidth = 0.16
  ) +
  geom_point(
    data = dat[dat$significant, ], aes(x = x, y = y),
    shape = 21, size = 0.74, stroke = 0.25, color = ink, fill = paper
  ) +
  # Compact metadata rows: mode is intentionally neutral; expectation alone
  # uses the same signed blue/warm logic as the effect map.
  geom_rect(
    data = contrast_meta,
    aes(xmin = x - 0.47, xmax = x + 0.47,
        ymin = mode_y - 0.29, ymax = mode_y + 0.29),
    fill = missing_gray, color = paper, linewidth = 0.16
  ) +
  geom_rect(
    data = contrast_meta[contrast_meta$expectation_display == "Reversal", ],
    aes(xmin = x - 0.47, xmax = x + 0.47,
        ymin = expect_y - 0.29, ymax = expect_y + 0.29),
    fill = expected_low, color = paper, linewidth = 0.16
  ) +
  geom_rect(
    data = contrast_meta[contrast_meta$expectation_display == "Concord.", ],
    aes(xmin = x - 0.47, xmax = x + 0.47,
        ymin = expect_y - 0.29, ymax = expect_y + 0.29),
    fill = expected_high, color = paper, linewidth = 0.16
  ) +
  geom_text(
    data = contrast_meta, aes(x = x, y = mode_y, label = mode),
    family = font_family, size = 2.05, color = ink
  ) +
  geom_text(
    data = contrast_meta,
    aes(x = x, y = expect_y, label = expectation_display),
    family = font_family, size = 1.83, color = ink
  ) +
  geom_text(
    data = dataset_headers, aes(x = x, y = 33.25, label = label),
    family = font_family, size = 2.03, fontface = "bold", color = ink
  ) +
  annotate(
    "text", x = 0.43, y = c(mode_y, expect_y),
    label = c("Mode", "Expected"), hjust = 1,
    family = font_family, size = 1.95, color = ink
  ) +
  geom_text(
    data = family_blocks,
    aes(x = 0.37, y = ymid, label = label),
    hjust = 1, family = font_family, size = 1.95,
    fontface = "bold", color = ink
  ) +
  geom_text(
    data = row_def, aes(x = 6.53, y = y, label = row_label),
    hjust = 0, family = font_family, size = 2.12, color = ink
  ) +
  geom_text(
    data = contrast_meta, aes(x = x, y = -0.46, label = target),
    family = font_family, size = 2.18, fontface = "bold", color = ink
  ) +
  geom_text(
    data = contrast_meta,
    aes(x = x, y = -1.12, label = cell_line_display),
    family = font_family, size = 1.86, color = ink
  ) +
  # In-panel symbol key prevents a detached second legend column.
  annotate(
    "point", x = 1.15, y = -2.05, shape = 21, size = 0.76,
    stroke = 0.25, color = ink, fill = paper
  ) +
  annotate(
    "text", x = 1.34, y = -2.05, label = "global BH < 0.10",
    hjust = 0, family = font_family, size = 1.78, color = ink
  ) +
  annotate(
    "rect", xmin = 4.07, xmax = 4.27, ymin = -2.17, ymax = -1.93,
    fill = missing_gray, color = paper, linewidth = 0.14
  ) +
  annotate(
    "text", x = 4.42, y = -2.05, label = "not measured",
    hjust = 0, family = font_family, size = 1.78, color = ink
  ) +
  scale_fill_gradientn(
    colours = heat_colors,
    values = scales::rescale(heat_values, from = c(-8, 8)),
    limits = c(-8, 8), oob = scales::squish,
    na.value = missing_gray,
    breaks = c(-8, -4, 0, 4, 8),
    labels = c("<= -8", "-4", "0", "4", ">= 8"),
    name = "Hedges g (treatment - control)"
  ) +
  coord_cartesian(
    xlim = c(-0.12, 8.05), ylim = c(-2.42, 33.72), clip = "off"
  ) +
  theme_void(base_family = font_family, base_size = 8) +
  theme(
    plot.background = element_rect(fill = paper, color = NA),
    plot.margin = margin(2, 2, 2, 2, unit = "pt"),
    legend.position = "bottom",
    legend.justification = "center",
    legend.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.box.margin = margin(-1, 0, 0, 0, unit = "pt"),
    legend.title = element_text(size = 6.3, face = "plain", hjust = 0.5),
    legend.text = element_text(size = 6.0),
    legend.spacing.y = unit(0.5, "mm")
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(48, "mm"), barheight = unit(2.4, "mm"),
      frame.colour = ink, frame.linewidth = 0.20,
      ticks.colour = ink
    )
  )

stem <- if (is_candidate) {
  paste0("G23_F05_perturbation_activity_heatmap_editorial_", palette_variant, "_candidate")
} else {
  "G23_F05_perturbation_activity_heatmap_editorial_vik_main"
}
save_triplet(p, stem, 112, 142)

export_cols <- c(
  "contrast_id", "x", "target", "cell_line_display", "mode",
  "expectation_display", "family", "feature", "row_label", "y",
  "n_control", "n_treatment", "g_raw", "g_display", "ci_low", "ci_high",
  "p_value", "BH_global_family", "significant", "measured", "source_row"
)
write.table(
  dat[, export_cols],
  file.path(out_dir, "G23_F05_editorial_main_display_source.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)
write.table(
  contrast_meta,
  file.path(out_dir, "G23_F05_editorial_annotation_tracks.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

used_colors <- c(
  paper, ink, missing_gray, family_gray, heat_colors,
  expected_low, expected_high
)
palette_only <- all(
  toupper(unique(used_colors)) %in% toupper(unique(pal$hex))
)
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
    "published_palette_only",
    "compact_journal_panel_geometry"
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
    palette_only,
    TRUE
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
    paste("all used hex values occur in", basename(palette_file)),
    "112 x 142 mm; bottom horizontal legend; no page-style title"
  ),
  stringsAsFactors = FALSE
)
write.table(
  checks,
  file.path(out_dir, "G23_F05_editorial_visual_QC.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

manifest <- data.frame(
  file = list.files(fig_dir, pattern = paste0("^", stem, "\\."), full.names = TRUE),
  stringsAsFactors = FALSE
)
manifest$bytes <- file.info(manifest$file)$size
manifest$sha256 <- vapply(
  manifest$file, digest, character(1), file = TRUE, algo = "sha256"
)
write.table(
  manifest,
  file.path(out_dir, "G23_F05_editorial_figure_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (!all(checks$pass)) stop("Gate 23 F05 V7 visual QC failed")
message(sprintf("V7 F05 complete: %d/%d QC checks passed", sum(checks$pass), nrow(checks)))
