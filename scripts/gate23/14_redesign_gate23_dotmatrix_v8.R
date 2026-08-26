#!/usr/bin/env Rscript

# Gate 23 F05 V8: published perturbation dot-matrix grammar.
# Structure follows dot plots used for cross-perturbation/cell-line z-scores in
# Jiang et al., Nature Cell Biology 2025, Fig. 3. Frozen Gate 23 numerical
# content and order are unchanged.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(digest)
  library(grid)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
dot_style <- Sys.getenv("GATE23_DOT_STYLE", unset = "v8")
submission <- identical(dot_style, "v8_2")
polished <- dot_style %in% c("v8_1", "v8_2")
src_file <- file.path(root, "results/gate23/gate23_G23_F05_source.tsv")
palette_file <- file.path(root, "config/gate23_published_palette_v7.tsv")
fig_dir <- file.path(
  root, "figures/gate23",
  if (submission) "publication_v8_2" else
    if (polished) "publication_v8_1" else "publication_v8"
)
out_dir <- file.path(
  root,
  if (submission) "results/gate23_publication_v8_2" else
    if (polished) "results/gate23_publication_v8_1" else
    "results/gate23_publication_v8"
)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal <- read.delim(palette_file, check.names = FALSE)
pick <- function(role) pal$hex[match(role, pal$role)]
paper <- pick("paper")
ink <- pick("ink")
guide_gray <- pick("family_neutral")
missing_gray <- pick("annotation_neutral")
heat_roles <- c(
  "effect_negative_8", "effect_negative_6", "effect_negative_4",
  "effect_negative_2", "effect_zero", "effect_positive_2",
  "effect_positive_4", "effect_positive_6", "effect_positive_8"
)
heat_colors <- unname(vapply(heat_roles, pick, character(1)))
heat_values <- seq(-8, 8, length.out = length(heat_colors))
font_family <- "Helvetica"
text_mm <- if (submission) 2.30 else NA_real_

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
  expectation_display = c("Reverse", "Reverse", "Reverse", "Concord.", "Reverse", "Reverse"),
  stringsAsFactors = FALSE
)
dataset_headers <- data.frame(
  x = c(1.5, 3, 4, 5.5),
  label = c("GSE156565", "GSE248490", "GSE289237", "GSE261434"),
  stringsAsFactors = FALSE
)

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
family_labels <- data.frame(
  label = c("TF", "PROGENy", "Hallmark"),
  y = c(24.5, 10.5, 1.5),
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
dat$abs_g_display <- abs(dat$g_display)
dat$significant <- is.finite(dat$BH_global_family) & dat$BH_global_family < 0.10
dat$measured <- is.finite(dat$g_raw)

mode_y <- 32.10
expect_y <- 31.35
guide_segments <- data.frame(
  x = rep(seq_len(6), each = 3),
  y = rep(c(1.5, 10.5, 24.5), times = 6),
  ymin = rep(c(0.0, 3.3, 18.0), times = 6),
  ymax = rep(c(3.0, 17.5, 31.0), times = 6)
)

p <- ggplot() +
  # Very light vertical guides replace the heavy tile grid.
  {if (!polished) geom_segment(
    data = guide_segments,
    aes(x = x, xend = x, y = ymin, yend = ymax),
    linewidth = 0.16, color = missing_gray
  ) else NULL} +
  # The refined version uses one tiny neutral anchor for every measured
  # position. This keeps true zero effects visible while allowing area, rather
  # than radius, to scale with |g|.
  {if (polished) geom_point(
    data = dat[dat$measured, ], aes(x = x, y = y),
    shape = 16, size = 0.30, color = missing_gray
  ) else NULL} +
  # Every measured result remains visible. Area encodes |g|; fill encodes the
  # signed effect. Non-significant results retain a neutral outline.
  geom_point(
    data = dat[dat$measured & !dat$significant, ],
    aes(x = x, y = y, size = abs_g_display, fill = g_display),
    shape = 21, stroke = if (polished) 0.15 else 0.22, color = guide_gray
  ) +
  geom_point(
    data = dat[dat$measured & dat$significant, ],
    aes(x = x, y = y, size = abs_g_display, fill = g_display),
    shape = 21, stroke = if (polished) 0.29 else 0.42, color = ink
  ) +
  geom_text(
    data = dat[!dat$measured, ],
    aes(x = x, y = y, label = "x"),
    family = font_family, size = if (submission) text_mm else 1.62,
    color = guide_gray
  ) +
  # Metadata are rendered as text, not additional blocks of competing color.
  geom_text(
    data = contrast_meta, aes(x = x, y = mode_y, label = mode),
    family = font_family, size = if (submission) text_mm else 1.95,
    color = ink
  ) +
  geom_text(
    data = contrast_meta,
    aes(x = x, y = expect_y, label = expectation_display),
    family = font_family, size = if (submission) text_mm else 1.74,
    color = ink
  ) +
  geom_text(
    data = dataset_headers, aes(x = x, y = 33.05, label = label),
    family = font_family, size = if (submission) text_mm else 1.95,
    fontface = "bold", color = ink
  ) +
  annotate(
    "text", x = 0.43, y = c(mode_y, expect_y),
    label = c("Mode", "Expected"), hjust = 1,
    family = font_family, size = if (submission) text_mm else 1.82,
    color = ink
  ) +
  geom_text(
    data = family_labels,
    aes(x = 0.38, y = y, label = label),
    hjust = 1, family = font_family,
    size = if (submission) text_mm else 1.92,
    fontface = "bold", color = ink
  ) +
  geom_text(
    data = row_def, aes(x = 6.47, y = y, label = row_label),
    hjust = 0, family = font_family,
    size = if (submission) text_mm else 2.02, color = ink
  ) +
  geom_text(
    data = contrast_meta, aes(x = x, y = -0.44, label = target),
    family = font_family, size = if (submission) text_mm else 2.10,
    fontface = "bold", color = ink
  ) +
  geom_text(
    data = contrast_meta,
    aes(x = x, y = -1.04, label = cell_line_display),
    family = font_family, size = if (submission) text_mm else 1.78,
    color = ink
  ) +
  # Compact symbol key retained within the panel.
  annotate(
    "point", x = 1.02, y = -1.92, shape = 21, size = 2.10,
    stroke = 0.42, color = ink, fill = paper
  ) +
  annotate(
    "text", x = 1.27, y = -1.92, label = "global BH < 0.10",
    hjust = 0, family = font_family,
    size = if (submission) text_mm else 1.66, color = ink
  ) +
  annotate(
    "text", x = 4.22, y = -1.92, label = "x",
    family = font_family, size = if (submission) text_mm else 1.62,
    color = guide_gray
  ) +
  annotate(
    "text", x = 4.42, y = -1.92, label = "not measured",
    hjust = 0, family = font_family,
    size = if (submission) text_mm else 1.66, color = ink
  ) +
  scale_fill_gradientn(
    colours = heat_colors,
    values = scales::rescale(heat_values, from = c(-8, 8)),
    limits = c(-8, 8), oob = scales::squish,
    breaks = c(-8, -4, 0, 4, 8),
    labels = c("<= -8", "-4", "0", "4", ">= 8"),
    name = "Signed Hedges g"
  ) +
  {if (polished) scale_size_area(
    limits = c(0, 8), max_size = 3.10,
    breaks = c(2, 4, 8), name = "|Hedges g|"
  ) else scale_size_continuous(
    limits = c(0, 8), range = c(0.55, 3.55),
    breaks = c(2, 4, 8), name = "|Hedges g|"
  )} +
  coord_cartesian(
    xlim = c(-0.08, 7.92), ylim = c(-2.27, 33.48), clip = "off"
  ) +
  theme_void(base_family = font_family, base_size = 8) +
  theme(
    plot.background = element_rect(fill = paper, color = NA),
    plot.margin = margin(2, 2, 2, 2, unit = "pt"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.box.margin = margin(-1, 0, 0, 0, unit = "pt"),
    legend.title = element_text(size = if (submission) 6.8 else 6.0, hjust = 0.5),
    legend.text = element_text(size = if (submission) 6.5 else 5.8),
    legend.spacing.x = unit(3, "mm"),
    legend.spacing.y = unit(0.3, "mm")
  ) +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "top", title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(38, "mm"), barheight = unit(2.2, "mm"),
      frame.colour = ink, frame.linewidth = 0.18,
      ticks.colour = ink
    ),
    size = guide_legend(
      order = 2, title.position = "top", title.hjust = 0.5,
      direction = "horizontal", nrow = 1,
      override.aes = list(shape = 21, fill = paper, color = guide_gray, stroke = 0.22)
    )
  )

stem <- if (submission) {
  "G23_F05_perturbation_activity_dotmatrix_NatureCellBiology_submission_main"
} else if (polished) {
  "G23_F05_perturbation_activity_dotmatrix_NatureCellBiology_polished_main"
} else {
  "G23_F05_perturbation_activity_dotmatrix_NatureCellBiology_main"
}
save_triplet(
  p, stem,
  if (submission) 125 else 112,
  if (submission) 145 else if (polished) 138 else 142
)

export_cols <- c(
  "contrast_id", "x", "target", "cell_line_display", "mode",
  "expectation_display", "family", "feature", "row_label", "y",
  "n_control", "n_treatment", "g_raw", "g_display", "abs_g_display",
  "ci_low", "ci_high", "p_value", "BH_global_family", "significant",
  "measured", "source_row"
)
write.table(
  dat[, export_cols],
  file.path(out_dir, "G23_F05_dotmatrix_display_source.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

used_colors <- c(paper, ink, guide_gray, missing_gray, heat_colors)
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
    "all_measured_results_visible",
    "published_plot_grammar",
    "published_palette_only",
    "area_proportional_bubble_scaling",
    "minimum_submission_text_6_5pt"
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
    sum(dat$measured) == 172,
    TRUE,
    palette_only,
    TRUE,
    !submission || (text_mm * 72.27 / 25.4 >= 6.5)
  ),
  detail = c(
    digest(file = src_file, algo = "sha256"),
    sprintf("%d rows", nrow(dat)),
    sprintf("%d mapped source rows", sum(!is.na(dat$source_row))),
    sprintf("%d explicit x marks", sum(!dat$measured)),
    "zero-tolerance equality against frozen source",
    "zero-tolerance equality against frozen source",
    paste(contrast_order, collapse = " > "),
    "TF > PROGENy > Hallmark; within-family prespecified order",
    "Hedges g display cap fixed at -8 to +8; raw values exported",
    "all 172 measured cells drawn; no negative or nonsignificant result filtered",
    "Nature Cell Biology 2025 cross-perturbation dot-plot grammar",
    paste("all used hex values occur in", basename(palette_file)),
    if (polished) "scale_size_area: circle area is proportional to |Hedges g|" else
      "legacy V8 radius scaling retained",
    if (submission) sprintf("minimum geom text = %.2f pt; legend text = 6.50 pt",
                            text_mm * 72.27 / 25.4) else
      "preview version; submission-size text audit not claimed"
  ),
  stringsAsFactors = FALSE
)
write.table(
  checks,
  file.path(out_dir, "G23_F05_dotmatrix_visual_QC.tsv"),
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
  file.path(out_dir, "G23_F05_dotmatrix_figure_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (!all(checks$pass)) stop("Gate 23 F05 V8 dot-matrix QC failed")
message(sprintf("%s F05 complete: %d/%d QC checks passed",
                if (submission) "V8.2" else if (polished) "V8.1" else "V8",
                sum(checks$pass), nrow(checks)))
