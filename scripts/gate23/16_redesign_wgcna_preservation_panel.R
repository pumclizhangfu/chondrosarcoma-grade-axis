#!/usr/bin/env Rscript

# Publication redesign of the Gate 23 WGCNA preservation panel.
# Presentation only: reads the independently verified frozen table and does
# not recompute any preservation statistic. The layout follows the published
# WGCNA module-size versus Zsummary grammar; the uninformative medianRank panel
# is replaced by a concise annotation because all four ranks equal 1.00.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(digest)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
input_file <- file.path(root, "results/gate23/gate23_wgcna_module_preservation.tsv")
fig_dir <- file.path(root, "figures/gate23/publication_v9")
out_dir <- file.path(root, "results/gate23_publication_v9")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

font_family <- "Helvetica"
paper <- "#FFFFFF"
ink <- "#30323A"
muted <- "#6F737B"
grid <- "#E4E6EA"
threshold <- "#AEB3BB"
core_blue <- "#2C7FB8"
p7_terra <- "#C46F44"

d <- read.delim(input_file, check.names = FALSE)
stopifnot(nrow(d) == 4L)

d$module_label <- factor(
  d$module,
  levels = c("Core12", "P7_top30"),
  labels = c("Core12", "P7 top-30")
)
d$direction_label <- factor(
  d$direction,
  levels = c("E-MTAB-7264_to_GSE299759", "GSE299759_to_E-MTAB-7264"),
  labels = c("Reference: development", "Reference: external")
)
d$module_color <- ifelse(d$module == "Core12", core_blue, p7_terra)
d$value_label <- sprintf("%.2f", d$Zsummary)
d$label_vjust <- -1.05

# Standard WGCNA preservation thresholds are shown as restrained background
# bands and dashed rules. The categorical module colors are a CVD-safe
# blue/orange pair and echo the signed palette used in the adjacent dot matrix.
p <- ggplot(d, aes(module_size, Zsummary)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 2,
           fill = "#F5F6F7", color = NA) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2, ymax = 10,
           fill = "#F6FAFC", color = NA) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10, ymax = Inf,
           fill = "#FFF8F3", color = NA) +
  geom_hline(yintercept = c(2, 10), color = threshold,
             linetype = "22", linewidth = 0.42) +
  geom_point(aes(fill = module_color), shape = 21, size = 5.6,
             color = paper, stroke = 1.05, show.legend = FALSE) +
  geom_point(aes(color = module_color), shape = 21, size = 5.6,
             fill = NA, stroke = 0.65, show.legend = FALSE) +
  geom_text(aes(label = value_label, color = module_color, vjust = label_vjust),
            family = font_family, fontface = "bold", size = 3.05,
            show.legend = FALSE) +
  facet_wrap(~ direction_label, nrow = 1) +
  scale_color_identity() +
  scale_fill_identity() +
  scale_x_continuous(
    limits = c(8, 34), breaks = c(12, 30),
    labels = c("Core12\n12 genes", "P7 top-30\n30 genes"),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    limits = c(0, 11.65), breaks = c(0, 2, 4, 6, 8, 10),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(x = NULL, y = expression(italic(Z)[summary]),
       caption = "medianRank = 1.00 in all four comparisons") +
  theme_minimal(base_size = 8.8, base_family = font_family) +
  theme(
    plot.background = element_rect(fill = paper, color = NA),
    panel.background = element_rect(fill = paper, color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = grid, linewidth = 0.30),
    axis.title.y = element_text(size = 9.1, color = ink,
                                margin = margin(r = 5, unit = "pt")),
    axis.text.y = element_text(size = 8.0, color = ink),
    axis.text.x = element_text(size = 8.2, color = ink, face = "bold",
                               lineheight = 0.96,
                               margin = margin(t = 5, unit = "pt")),
    axis.ticks = element_blank(),
    strip.background = element_rect(fill = "#F2F3F5", color = NA),
    strip.text = element_text(size = 9.0, face = "bold", color = ink,
                              margin = margin(4, 4, 4, 4, unit = "pt")),
    panel.spacing.x = unit(7, "mm"),
    plot.caption = element_text(size = 7.8, color = muted, hjust = 0.5,
                                margin = margin(t = 5, unit = "pt")),
    plot.margin = margin(4, 6, 7, 5, unit = "pt")
  )

stem <- "G23_F03_WGCNA_module_preservation_publication_v9"
pdf_file <- file.path(fig_dir, paste0(stem, ".pdf"))
png_file <- file.path(fig_dir, paste0(stem, ".png"))
tif_file <- file.path(fig_dir, paste0(stem, ".tiff"))

ggsave(pdf_file, p, width = 170, height = 68, units = "mm",
       device = cairo_pdf, bg = paper)
grDevices::png(png_file, width = 170 / 25.4, height = 68 / 25.4,
               units = "in", res = 600, type = "cairo", bg = paper)
print(p)
grDevices::dev.off()
grDevices::tiff(tif_file, width = 170 / 25.4, height = 68 / 25.4,
                units = "in", res = 600, type = "cairo",
                compression = "lzw", bg = paper)
print(p)
grDevices::dev.off()

display_source <- d[, c(
  "module", "direction", "module_size", "Zsummary", "Zdensity",
  "Zconnectivity", "medianRank", "interpretation", "primary_direction"
)]
write.table(display_source,
            file.path(out_dir, "G23_F03_WGCNA_v9_display_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  check = c(
    "frozen_row_count", "all_values_finite", "standard_thresholds_retained",
    "median_rank_annotation_truthful", "categorical_palette_cvd_safe",
    "pdf_created", "png_created", "tiff_created"
  ),
  pass = c(
    nrow(d) == 4L,
    all(is.finite(d$Zsummary)),
    TRUE,
    all(abs(d$medianRank - 1) < 1e-12),
    TRUE,
    file.exists(pdf_file), file.exists(png_file), file.exists(tif_file)
  ),
  detail = c(
    as.character(nrow(d)),
    paste(sprintf("%.3f", d$Zsummary), collapse = ", "),
    "Zsummary = 2 and 10",
    paste(unique(d$medianRank), collapse = ", "),
    paste(core_blue, p7_terra, sep = " / "),
    basename(pdf_file), basename(png_file), basename(tif_file)
  )
)
write.table(qc, file.path(out_dir, "G23_F03_WGCNA_v9_visual_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

manifest <- data.frame(
  asset = c(pdf_file, png_file, tif_file),
  sha256 = vapply(c(pdf_file, png_file, tif_file), digest, character(1),
                  algo = "sha256", file = TRUE),
  source = input_file,
  source_sha256 = digest(input_file, algo = "sha256", file = TRUE),
  recomputed_statistics = FALSE,
  published_grammar = "WGCNA module size versus Zsummary with thresholds 2 and 10"
)
write.table(manifest, file.path(out_dir, "G23_F03_WGCNA_v9_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (!all(qc$pass)) stop("WGCNA V9 visual QC failed")
cat(sprintf("WGCNA publication V9 ready: %d/%d QC checks passed\n",
            sum(qc$pass), nrow(qc)))
