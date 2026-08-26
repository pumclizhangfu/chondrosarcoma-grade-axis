#!/usr/bin/env Rscript

# Gate 23 WGCNA V10: compact publication dot matrix.
# The geometry deliberately mirrors the accepted Gate 23 perturbation dot
# matrix. Frozen preservation statistics are displayed without recomputation.
# Fill and area both encode the positive WGCNA Z statistic; the palette is the
# sequential cool arm of the registered Crameri vik publication palette.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(digest)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
src_file <- file.path(root, "results/gate23/gate23_wgcna_module_preservation.tsv")
palette_file <- file.path(root, "config/gate23_published_palette_v7.tsv")
fig_dir <- file.path(root, "figures/gate23/publication_v10")
out_dir <- file.path(root, "results/gate23_publication_v10")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal <- read.delim(palette_file, check.names = FALSE)
pick <- function(role) pal$hex[match(role, pal$role)]
paper <- pick("paper")
ink <- pick("ink")
guide_gray <- pick("family_neutral")
grid_gray <- pick("annotation_neutral")
z_colors <- unname(vapply(
  c("effect_zero", "effect_negative_2", "effect_negative_4",
    "effect_negative_6", "effect_negative_8"),
  pick, character(1)
))
z_knots <- c(0, 2, 6, 10, 18)
font_family <- "Helvetica"

raw <- read.delim(src_file, check.names = FALSE)
stopifnot(nrow(raw) == 4L)

metric_def <- data.frame(
  metric = c("Zsummary", "Zdensity", "Zconnectivity"),
  y = c(3, 2, 1),
  label = c("Zsummary", "Zdensity", "Zconnectivity"),
  stringsAsFactors = FALSE
)
column_def <- data.frame(
  module = c("Core12", "Core12", "P7_top30", "P7_top30"),
  direction = c(
    "E-MTAB-7264_to_GSE299759", "GSE299759_to_E-MTAB-7264",
    "E-MTAB-7264_to_GSE299759", "GSE299759_to_E-MTAB-7264"
  ),
  x = c(1, 2, 3.35, 4.35),
  reference = c("Dev ref.", "Ext ref.", "Dev ref.", "Ext ref."),
  stringsAsFactors = FALSE
)

dat <- merge(raw, column_def, by = c("module", "direction"), sort = FALSE)
dat <- merge(dat, metric_def, by = NULL, sort = FALSE)
dat$value <- mapply(function(i, m) dat[[m]][i], seq_len(nrow(dat)), dat$metric)
dat <- dat[order(-dat$y, dat$x), ]
dat$display <- ifelse(dat$value < 1, sprintf("%.2f", dat$value), sprintf("%.1f", dat$value))
dat$small <- dat$value < 1
dat$text_x <- ifelse(dat$small, dat$x + 0.20, dat$x)
dat$text_hjust <- ifelse(dat$small, 0, 0.5)
dat$text_color <- ifelse(dat$value >= 6, paper, ink)
dat$text_color[dat$small] <- ink

module_headers <- data.frame(
  x = c(1.5, 3.85), y = 4.28,
  label = c("Core12", "P7 top-30"), stringsAsFactors = FALSE
)
row_labels <- metric_def
summary_status <- subset(dat, metric == "Zsummary")
summary_status$status <- ifelse(summary_status$value > 10, "strong", "moderate")

p <- ggplot() +
  geom_vline(xintercept = 2.675, color = grid_gray, linewidth = 0.45) +
  geom_hline(yintercept = c(1.5, 2.5), color = grid_gray, linewidth = 0.28) +
  geom_point(
    data = dat, aes(x = x, y = y, size = value, fill = value),
    shape = 21, color = guide_gray, stroke = 0.24
  ) +
  geom_text(
    data = dat,
    aes(x = text_x, y = y, label = display, hjust = text_hjust,
        color = text_color),
    family = font_family, size = 2.15, fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_identity() +
  geom_text(
    data = module_headers, aes(x = x, y = y, label = label),
    family = font_family, size = 2.75, fontface = "bold", color = ink
  ) +
  geom_text(
    data = column_def, aes(x = x, y = 3.73, label = reference),
    family = font_family, size = 2.20, color = ink
  ) +
  geom_text(
    data = row_labels, aes(x = 5.05, y = y, label = label),
    hjust = 0, family = font_family, size = 2.35, color = ink
  ) +
  scale_fill_gradientn(
    colours = z_colors,
    values = scales::rescale(z_knots, from = c(0, 18)),
    limits = c(0, 18), oob = scales::squish,
    breaks = c(0, 2, 6, 10, 18),
    name = "Preservation Z"
  ) +
  scale_size_area(
    limits = c(0, 18), max_size = 9.2,
    breaks = c(2, 10, 18), name = "|Z|"
  ) +
  coord_cartesian(xlim = c(0.55, 5.92), ylim = c(0.08, 4.47), clip = "off") +
  theme_void(base_family = font_family, base_size = 8) +
  theme(
    plot.background = element_rect(fill = paper, color = NA),
    plot.margin = margin(3, 3, 2, 3, unit = "pt"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.margin = margin(-1, 0, 0, 0, unit = "pt"),
    legend.box.margin = margin(-2, 0, 0, 0, unit = "pt"),
    legend.title = element_text(size = 6.8, hjust = 0.5),
    legend.text = element_text(size = 6.5),
    legend.spacing.x = unit(3, "mm")
  ) +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "top", title.hjust = 0.5,
      direction = "horizontal", barwidth = unit(36, "mm"),
      barheight = unit(2.2, "mm"), frame.colour = guide_gray,
      frame.linewidth = 0.18, ticks.colour = guide_gray
    ),
    size = guide_legend(
      order = 2, title.position = "top", title.hjust = 0.5,
      direction = "horizontal", nrow = 1,
      override.aes = list(shape = 21, fill = paper,
                          color = guide_gray, stroke = 0.22)
    )
  )

stem <- "G23_F03_WGCNA_preservation_dotmatrix_v10"
pdf_file <- file.path(fig_dir, paste0(stem, ".pdf"))
png_file <- file.path(fig_dir, paste0(stem, ".png"))
tif_file <- file.path(fig_dir, paste0(stem, ".tiff"))

ggsave(pdf_file, p, width = 125, height = 70, units = "mm",
       device = cairo_pdf, bg = paper)
grDevices::png(png_file, width = 125 / 25.4, height = 70 / 25.4,
               units = "in", res = 600, type = "cairo", bg = paper)
print(p)
grDevices::dev.off()
grDevices::tiff(tif_file, width = 125 / 25.4, height = 70 / 25.4,
                units = "in", res = 600, type = "cairo",
                compression = "lzw", bg = paper)
print(p)
grDevices::dev.off()

write.table(dat,
            file.path(out_dir, "G23_F03_WGCNA_dotmatrix_v10_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

used_colors <- c(paper, ink, guide_gray, grid_gray, z_colors)
palette_only <- all(toupper(unique(used_colors)) %in%
                      toupper(unique(pal$hex)))
qc <- data.frame(
  check = c(
    "frozen_four_comparisons", "complete_three_by_four_grid",
    "summary_values_unchanged", "density_values_unchanged",
    "connectivity_values_unchanged", "published_palette_only",
    "standard_summary_classification", "pdf_created", "png_created",
    "tiff_created"
  ),
  pass = c(
    nrow(raw) == 4L, nrow(dat) == 12L,
    all(sort(dat$value[dat$metric == "Zsummary"]) == sort(raw$Zsummary)),
    all(sort(dat$value[dat$metric == "Zdensity"]) == sort(raw$Zdensity)),
    all(sort(dat$value[dat$metric == "Zconnectivity"]) == sort(raw$Zconnectivity)),
    palette_only,
    sum(summary_status$value > 10) == 1L,
    file.exists(pdf_file), file.exists(png_file), file.exists(tif_file)
  ),
  detail = c(
    nrow(raw), nrow(dat),
    paste(sprintf("%.3f", raw$Zsummary), collapse = ", "),
    paste(sprintf("%.3f", raw$Zdensity), collapse = ", "),
    paste(sprintf("%.3f", raw$Zconnectivity), collapse = ", "),
    basename(palette_file), "3 moderate / 1 strong",
    basename(pdf_file), basename(png_file), basename(tif_file)
  )
)
write.table(qc,
            file.path(out_dir, "G23_F03_WGCNA_dotmatrix_v10_visual_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

manifest <- data.frame(
  asset = c(pdf_file, png_file, tif_file),
  sha256 = vapply(c(pdf_file, png_file, tif_file), digest, character(1),
                  algo = "sha256", file = TRUE),
  source = src_file,
  source_sha256 = digest(src_file, algo = "sha256", file = TRUE),
  recomputed_statistics = FALSE,
  published_grammar = "Nature Cell Biology-style activity dot matrix",
  published_palette = basename(palette_file)
)
write.table(manifest,
            file.path(out_dir, "G23_F03_WGCNA_dotmatrix_v10_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (!all(qc$pass)) stop("WGCNA V10 visual QC failed")
cat(sprintf("WGCNA dot matrix V10 ready: %d/%d QC checks passed\n",
            sum(qc$pass), nrow(qc)))
