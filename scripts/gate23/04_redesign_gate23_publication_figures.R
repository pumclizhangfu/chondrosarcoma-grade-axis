#!/usr/bin/env Rscript

# Gate 23 publication redraw.
# This script changes presentation only. It reads the frozen Gate 23 source
# tables, never recomputes an effect or P value, and writes to a separate v2
# directory so the independently verified Gate 23 analysis remains intact.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(scales)
  library(digest)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
variant <- Sys.getenv("GATE23_PUBLICATION_VARIANT", unset = "v2")
use_v4 <- identical(variant, "v4_uan_rdbu")
use_v5 <- identical(variant, "v5_natcancer_sarcoma")
src_dir <- file.path(root, "results/gate23")
fig_dir <- file.path(root, "figures/gate23",
                     if (use_v5) "publication_v5" else
                       if (use_v4) "publication_v4" else "publication_v2")
out_dir <- file.path(root,
                     if (use_v5) "results/gate23_publication_v5" else
                       if (use_v4) "results/gate23_publication_v4" else
                         "results/gate23_publication_v2")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

font_family <- "Helvetica"
paper <- "#FFFFFF"
ink <- "#000000"
soft_ink <- if (use_v4 || use_v5) "#000000" else "#595959"
row_gray <- "#EDEDED"
na_gray <- if (use_v4 || use_v5) "#EDEDED" else "#D3D3D3"
heat_low <- if (use_v5) "#416BB3" else if (use_v4) "#053061" else "#2C7FB8"
heat_mid <- if (use_v5) "#161225" else "#F7F7F7"
heat_high <- if (use_v5) "#F0E91D" else if (use_v4) "#67001F" else "#D6604D"
heat_colors <- if (use_v5) {
  c("#416BB3", "#3753A4", "#161225", "#7E953B", "#CADB2B", "#F0E91D")
} else if (use_v4) {
  c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
    "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F")
} else NULL
heat_values <- if (use_v5) c(-1, -0.5, 0, 0.3, 0.7, 1) else
  if (use_v4) seq(-1, 1, length.out = length(heat_colors)) else NULL
enrich_low <- heat_low
enrich_mid <- heat_mid
enrich_high <- heat_high
dev_blue <- if (use_v5) "#389EB8" else if (use_v4) "#2166AC" else "#1F78B4"
ext_red <- if (use_v5) "#E31E72" else if (use_v4) "#B2182B" else "#E31A1C"
study_blue <- if (use_v5) "#416BB3" else if (use_v4) "#2166AC" else "#333399"
ci_ink <- if (use_v4 || use_v5) "#000000" else "#231F20"
null_gray <- if (use_v4 || use_v5) "#BEBEBE" else "#808080"

effect_fill_scale <- function(limits, breaks, name, na.value = na_gray,
                              low = heat_low, mid = heat_mid, high = heat_high) {
  if (use_v4 || use_v5) {
    scale_positions <- if (use_v5) {
      scales::rescale(heat_values, from = c(-1, 1))
    } else {
      scales::rescale(seq(limits[1], limits[2], length.out = length(heat_colors)))
    }
    scale_fill_gradientn(
      colours = heat_colors,
      values = scale_positions,
      limits = limits, oob = scales::squish, na.value = na.value,
      breaks = breaks, name = name
    )
  } else {
    scale_fill_gradient2(
      low = low, mid = mid, high = high, midpoint = 0,
      limits = limits, oob = scales::squish, na.value = na.value,
      breaks = breaks, name = name
    )
  }
}

theme_jtm <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = paper, color = NA),
      panel.background = element_rect(fill = paper, color = NA),
      plot.title = element_text(size = base_size + 1, face = "bold", hjust = 0),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, color = ink),
      axis.line = element_line(color = ink, linewidth = 0.35),
      axis.ticks = element_line(color = ink, linewidth = 0.30),
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 0.5),
      strip.text = element_text(size = base_size, face = "bold", color = ink),
      strip.background = element_rect(fill = paper, color = ink, linewidth = 0.35),
      plot.margin = margin(4, 5, 4, 5, unit = "pt")
    )
}

save_triplet <- function(plot, stem, width_mm, height_mm) {
  pdf_file <- file.path(fig_dir, paste0(stem, ".pdf"))
  png_file <- file.path(fig_dir, paste0(stem, ".png"))
  tif_file <- file.path(fig_dir, paste0(stem, ".tiff"))
  ggsave(pdf_file, plot, width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = paper)
  grDevices::png(png_file, width = width_mm / 25.4, height = height_mm / 25.4,
                 units = "in", res = 600, type = "cairo", bg = paper)
  print(plot)
  grDevices::dev.off()
  grDevices::tiff(tif_file, width = width_mm / 25.4, height = height_mm / 25.4,
                  units = "in", res = 600, type = "cairo", compression = "lzw",
                  bg = paper)
  print(plot)
  grDevices::dev.off()
}

read_frozen <- function(id) {
  read.delim(file.path(src_dir, paste0("gate23_", id, "_source.tsv")),
             check.names = FALSE)
}

# ---------------------------------------------------------------------------
# G23_F01: Xu Fig.5A numeric-matrix grammar, resized to a single-column panel.
# ---------------------------------------------------------------------------
f1 <- read_frozen("G23_F01")
tf_order <- unique(f1[order(f1$consensus_rank), c("feature", "consensus_rank")])
f1$feature_label <- sprintf("%02d  %s", f1$consensus_rank, f1$feature)
f1$feature_label <- factor(
  f1$feature_label,
  levels = rev(sprintf("%02d  %s", tf_order$consensus_rank, tf_order$feature))
)
f1$cohort_label <- factor(
  f1$cohort,
  levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development\nE-MTAB-7264", "External\nGSE299759")
)
f1$display_label <- ifelse(is.finite(f1$hedges_g), sprintf("%.2f", f1$hedges_g), "NA")
f1$significant <- is.finite(f1$BH_family_cohort) & f1$BH_family_cohort < 0.10
f1$fontface <- ifelse(f1$significant, "bold", "plain")
f1$text_color <- if (use_v5) {
  ifelse(is.finite(f1$hedges_g) & f1$hedges_g < 0.35, paper, ink)
} else {
  ifelse(is.finite(f1$hedges_g) & abs(f1$hedges_g) >= 0.85, paper, ink)
}
f1$text_color[!is.finite(f1$hedges_g)] <- soft_ink

p1 <- ggplot(f1, aes(cohort_label, feature_label, fill = hedges_g)) +
  geom_tile(color = paper, linewidth = 0.55) +
  geom_text(aes(label = display_label, color = text_color, fontface = fontface),
            family = font_family, size = 2.65, show.legend = FALSE) +
  scale_color_identity() +
  effect_fill_scale(limits = c(-1.4, 1.4), breaks = c(-1, 0, 1),
                    name = "Hedges g") +
  coord_fixed(ratio = 0.28, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_jtm(8.5) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(size = 8, face = "bold", lineheight = 0.95),
    axis.text.y = element_text(size = 8),
    legend.position = "bottom",
    legend.key.width = unit(26, "mm"), legend.key.height = unit(3, "mm"),
    legend.margin = margin(1, 0, 0, 0, unit = "pt")
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(28, "mm"), barheight = unit(3, "mm")))
save_triplet(p1, "G23_F01_candidate_TF_effect_heatmap_publication", 92, 105)
write.table(f1, file.path(out_dir, "G23_F01_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# G23_F02: Xu Fig.3C-F enrichment bubble grammar. Cohort is faceted so the
# effect axis, rather than two widely separated categorical positions, carries
# the quantitative comparison.
# ---------------------------------------------------------------------------
f2 <- read_frozen("G23_F02")
progeny_order <- c("Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT",
                   "MAPK", "NFkB", "PI3K", "TGFb", "TNFa", "Trail",
                   "VEGF", "WNT", "p53")
hallmark_order <- c("E2F_overlap_free", "G2M_overlap_free", "Hypoxia")
label_map <- c(
  Androgen = "Androgen", EGFR = "EGFR", Estrogen = "Estrogen",
  Hypoxia = "Hypoxia", `JAK-STAT` = "JAK-STAT", MAPK = "MAPK",
  NFkB = "NF-kB", PI3K = "PI3K", TGFb = "TGF-beta", TNFa = "TNF-alpha",
  Trail = "TRAIL", VEGF = "VEGF", WNT = "WNT", p53 = "p53",
  E2F_overlap_free = "E2F targets (overlap-free)",
  G2M_overlap_free = "G2M checkpoint (overlap-free)"
)
f2$family <- factor(f2$family, levels = c("PROGENy", "Hallmark"))
f2$feature_key <- paste(f2$family, f2$feature, sep = "::")
path_levels <- c(paste("PROGENy", rev(progeny_order), sep = "::"),
                 paste("Hallmark", rev(hallmark_order), sep = "::"))
f2$feature_key <- factor(f2$feature_key, levels = path_levels)
feature_labels <- setNames(unname(label_map[f2$feature]), as.character(f2$feature_key))
f2$cohort_label <- factor(
  f2$cohort, levels = c("E-MTAB-7264", "GSE299759"),
  labels = c("Development: E-MTAB-7264", "External: GSE299759")
)
f2$plot_size_v2 <- pmin(-log10(pmax(f2$BH_family_cohort, 1e-300)), 5)

p2 <- ggplot(f2, aes(hedges_g, feature_key)) +
  geom_vline(xintercept = 0, color = null_gray, linetype = 2, linewidth = 0.32) +
  geom_point(aes(fill = hedges_g, size = plot_size_v2), shape = 21,
             color = ci_ink, stroke = 0.25, alpha = 0.96) +
  facet_grid(rows = vars(family), cols = vars(cohort_label),
             scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = feature_labels) +
  scale_x_continuous(limits = c(-1.45, 1.45), breaks = c(-1, 0, 1),
                     expand = expansion(mult = c(0.05, 0.05))) +
  effect_fill_scale(limits = c(-1.4, 1.4), breaks = c(-1, 0, 1),
                    name = "Hedges g", low = enrich_low,
                    mid = enrich_mid, high = enrich_high) +
  scale_size_continuous(range = c(1.4, 5.2), limits = c(0, 5),
                        breaks = c(1, 2, 3, 4), name = expression(-log[10]~BH)) +
  labs(x = "Hedges g (higher-grade minus lower-grade)", y = NULL) +
  theme_jtm(8.2) +
  theme(
    panel.grid.major.x = element_line(
      color = if (use_v4 || use_v5) row_gray else "#E6E6E6", linewidth = 0.30),
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    strip.placement = "outside", strip.text.y.left = element_text(angle = 90),
    axis.text.y = element_text(size = 7.6),
    legend.position = "bottom", legend.box = "horizontal",
    panel.spacing.x = unit(7, "mm"), panel.spacing.y = unit(2.5, "mm")
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top", title.hjust = 0.5,
                          barwidth = unit(28, "mm"), barheight = unit(3, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        override.aes = list(fill = enrich_mid))
  )
save_triplet(p2, "G23_F02_pathway_effect_bubble_publication", 170, 112)
write.table(f2, file.path(out_dir, "G23_F02_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# G23_F03: direct, compact rendering of the two standard WGCNA preservation
# summaries. A 0.35-gene horizontal display nudge separates coincident reverse
# directions; true module size remains printed on the axis and in the source.
# ---------------------------------------------------------------------------
f3 <- read_frozen("G23_F03")
f3 <- unique(f3[, c("module", "direction", "module_size", "Zsummary",
                    "medianRank", "primary_direction")])
f3$direction_label <- factor(
  f3$direction,
  levels = c("E-MTAB-7264_to_GSE299759", "GSE299759_to_E-MTAB-7264"),
  labels = c("Development to external", "External to development")
)
f3$x_display <- f3$module_size + ifelse(f3$primary_direction, -0.40, 0.40)
f3$module_color <- ifelse(f3$module == "Core12", dev_blue, ext_red)
f3$value_vjust <- ifelse(f3$primary_direction, 1.75, -1.05)
module_axis_labels <- c(`12` = "Core12\n(n = 12)", `30` = "P7 top-30\n(n = 30)")

base_pres <- list(
  geom_point(aes(shape = direction_label, color = module_color), size = 3.2,
             stroke = 0.55),
  scale_color_identity(),
  scale_shape_manual(values = c("Development to external" = 16,
                                "External to development" = 17), name = NULL),
  scale_x_continuous(limits = c(8, 34), breaks = c(12, 30),
                     labels = module_axis_labels, expand = expansion(mult = 0)),
  labs(x = "Module size", y = NULL),
  theme_jtm(8.2),
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 1, 0, unit = "pt"),
        axis.text.x = element_text(face = "bold", lineheight = 0.95))
)

p3a <- ggplot(f3, aes(x_display, Zsummary)) +
  geom_hline(yintercept = 2, color = dev_blue, linetype = 2, linewidth = 0.45) +
  geom_hline(yintercept = 10, color = ext_red, linetype = 2, linewidth = 0.45) +
  base_pres +
  geom_text(aes(label = sprintf("%.2f", Zsummary), color = module_color,
                vjust = value_vjust),
            family = font_family, size = 2.45, show.legend = FALSE) +
  annotate("text", x = 33.7, y = 1.55, label = "moderate", hjust = 1,
           size = 2.25, family = font_family, color = dev_blue) +
  annotate("text", x = 33.7, y = 9.48, label = "strong", hjust = 1,
           size = 2.25, family = font_family, color = ext_red) +
  scale_y_continuous(limits = c(0, 11.25), breaks = c(0, 2, 4, 6, 8, 10)) +
  ggtitle("Zsummary")

p3b <- ggplot(f3, aes(x_display, medianRank)) +
  base_pres +
  scale_y_continuous(limits = c(0.85, 1.15), breaks = c(0.9, 1.0, 1.1)) +
  annotate("text", x = 33.7, y = 1.135,
           label = "All four comparisons = 1.00\n(lower rank = stronger preservation)",
           hjust = 1, vjust = 1, size = 2.2, lineheight = 0.95,
           family = font_family, color = soft_ink) +
  ggtitle("medianRank")

p3 <- (p3a | p3b) + plot_layout(guides = "collect") &
  theme(legend.position = "top")
save_triplet(p3, "G23_F03_WGCNA_module_preservation_publication", 170, 72)
write.table(f3, file.path(out_dir, "G23_F03_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# G23_F04: full Cochrane table-forest grammar. Context rows are retained and
# identified by a dagger; only the point fill changes (open square) to prevent
# contextual evidence being read as a primary cohort.
# ---------------------------------------------------------------------------
f4 <- read_frozen("G23_F04")
cohort_label_map <- c(
  `E-MTAB-7264` = "E-MTAB-7264",
  GSE299759 = "GSE299759",
  GSE303334 = "GSE303334\u2020",
  scRNA_patient_pseudobulk = "scRNA patient pseudobulk\u2020"
)
cohort_order <- c("E-MTAB-7264", "GSE299759", "GSE303334", "scRNA_patient_pseudobulk")
row_map <- list(
  Core12 = c(header = 10.4, `E-MTAB-7264` = 9.35, GSE299759 = 8.35,
             GSE303334 = 7.35, scRNA_patient_pseudobulk = 6.35),
  P7_top30 = c(header = 4.85, `E-MTAB-7264` = 3.80, GSE299759 = 2.80,
               GSE303334 = 1.80, scRNA_patient_pseudobulk = 0.80)
)
f4$y <- mapply(function(m, c) unname(row_map[[m]][c]), f4$module, f4$cohort)
f4$source_label <- unname(cohort_label_map[f4$cohort])
f4$n_label <- sprintf("%d / %d", f4$n_low, f4$n_high)
f4$effect_label <- sprintf("%.2f [%.2f, %.2f]", f4$g, f4$ci_low, f4$ci_high)
f4$primary <- f4$context_role == "primary_bulk"

shade_rows <- data.frame(y = sort(unique(f4$y))[seq_along(sort(unique(f4$y))) %% 2 == 0])
module_headers <- data.frame(
  y = c(row_map$Core12["header"], row_map$P7_top30["header"]),
  label = c("Core12", "P7 top-30")
)
ylims <- c(0.2, 11.25)

add_row_shading <- function() {
  lapply(shade_rows$y, function(yv)
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = yv - 0.47, ymax = yv + 0.47,
             fill = row_gray, color = NA))
}

left_table <- ggplot() +
  add_row_shading() +
  geom_text(data = module_headers, aes(x = 0.01, y = y, label = label),
            hjust = 0, vjust = 0.5, family = font_family, fontface = "bold", size = 3.05) +
  geom_text(data = f4, aes(x = 0.03, y = y, label = source_label),
            hjust = 0, family = font_family, size = 2.65,
            color = ifelse(f4$primary, ink, soft_ink)) +
  geom_text(data = f4, aes(x = 0.96, y = y, label = n_label),
            hjust = 1, family = font_family, size = 2.55, color = ink) +
  annotate("text", x = 0.03, y = 11.08, label = "Cohort / context", hjust = 0,
           family = font_family, fontface = "bold", size = 2.6) +
  annotate("text", x = 0.96, y = 11.08, label = "n low / high", hjust = 1,
           family = font_family, fontface = "bold", size = 2.6) +
  coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off") +
  theme_void(base_family = font_family) +
  theme(plot.margin = margin(4, 2, 15, 3, unit = "pt"))

mid_forest <- ggplot(f4, aes(g, y)) +
  add_row_shading() +
  geom_vline(xintercept = 0, color = null_gray, linetype = 2, linewidth = 0.42) +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = y),
               color = ci_ink, linewidth = 0.48) +
  geom_point(data = subset(f4, primary), shape = 15, color = study_blue, size = 2.8) +
  geom_point(data = subset(f4, !primary), shape = 22, color = study_blue,
             fill = paper, stroke = 0.65, size = 2.8) +
  scale_x_continuous(limits = c(-3, 6), breaks = c(-2, 0, 2, 4, 6),
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = ylims, breaks = NULL) +
  labs(x = "Hedges g (higher-grade minus lower-grade)", y = NULL) +
  theme_jtm(8.2) +
  theme(
    panel.grid.major.x = element_line(
      color = if (use_v4 || use_v5) row_gray else "#E6E6E6", linewidth = 0.30),
    panel.grid.minor = element_blank(), axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(4, 2, 4, 2, unit = "pt")
  )

right_table <- ggplot() +
  add_row_shading() +
  geom_text(data = f4, aes(x = 0.02, y = y, label = effect_label),
            hjust = 0, family = font_family, size = 2.55, color = ink) +
  annotate("text", x = 0.02, y = 11.08, label = "Hedges g [95% CI]", hjust = 0,
           family = font_family, fontface = "bold", size = 2.6) +
  coord_cartesian(xlim = c(0, 1), ylim = ylims, clip = "off") +
  theme_void(base_family = font_family) +
  theme(plot.margin = margin(4, 3, 15, 2, unit = "pt"))

p4 <- cowplot::plot_grid(left_table, mid_forest, right_table,
                         nrow = 1, rel_widths = c(1.35, 1.20, 0.92), align = "h")
save_triplet(p4, "G23_F04_module_effect_forest_publication", 170, 92)
write.table(f4, file.path(out_dir, "G23_F04_display_source.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# G23_F05: Xu Fig.5A numeric-matrix grammar. Raw g is printed in every
# evaluable cell. The color-only display is symmetrically squished at +/-8 so
# small and medium effects remain visible despite n=3 variance-driven extremes.
# ---------------------------------------------------------------------------
f5_raw <- read_frozen("G23_F05")
f5_raw$source_row <- seq_len(nrow(f5_raw))
tf_order_f5 <- c("E2F4", "FOXM1", "NFYA", "NFYB", "MYC", "YY1", "CREB1",
                 "SOX2", "AR", "NANOG", "NFE2L2", "SPI1", "STAT3")
prog_order_f5 <- progeny_order
hall_order_f5 <- hallmark_order
activity_levels <- c(paste("TF", rev(tf_order_f5), sep = "::"),
                     paste("PROGENy", rev(prog_order_f5), sep = "::"),
                     paste("Hallmark", rev(hall_order_f5), sep = "::"))
activity_labels <- c(
  setNames(tf_order_f5, paste("TF", tf_order_f5, sep = "::")),
  setNames(unname(label_map[prog_order_f5]), paste("PROGENy", prog_order_f5, sep = "::")),
  setNames(unname(label_map[hall_order_f5]), paste("Hallmark", hall_order_f5, sep = "::"))
)
contrast_order <- c("GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
                    "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353")
contrast_labels <- c(
  GSE156565_HIF1A = "HIF1A KD\nGSE156565",
  GSE156565_EPAS1 = "EPAS1 KD\nGSE156565",
  GSE248490_SIRT1 = "SIRT1 KD\nGSE248490",
  GSE289237_HMGA2 = "HMGA2 OE\nGSE289237",
  GSE261434_L2975 = "Enasidenib\nL2975",
  GSE261434_SW1353 = "Enasidenib\nSW1353"
)
# Build the complete 30 x 6 display grid. Eight genuinely unmeasured TF cells
# were absent from the frozen long table; they are added as explicit NA tiles,
# never imputed, so white space cannot be mistaken for a zero effect.
activity_grid <- data.frame(activity_key = activity_levels, stringsAsFactors = FALSE)
activity_split <- strsplit(activity_grid$activity_key, "::", fixed = TRUE)
activity_grid$family <- vapply(activity_split, `[`, character(1), 1)
activity_grid$feature <- vapply(activity_split, `[`, character(1), 2)
full_grid <- merge(
  data.frame(contrast_id = contrast_order, contrast_order_index = seq_along(contrast_order)),
  transform(activity_grid, activity_order_index = seq_len(nrow(activity_grid))),
  by = NULL
)
f5 <- merge(full_grid, f5_raw, by = c("contrast_id", "family", "feature"),
            all.x = TRUE, sort = FALSE)
f5 <- f5[order(f5$contrast_order_index, f5$activity_order_index), ]
f5$family <- factor(f5$family, levels = c("TF", "PROGENy", "Hallmark"))
f5$activity_key <- factor(f5$activity_key, levels = activity_levels)
f5$contrast_label <- factor(f5$contrast_id, levels = contrast_order,
                            labels = unname(contrast_labels[contrast_order]))
f5$g_raw <- f5$hedges_g_treatment_minus_control
f5$g_display <- pmax(pmin(f5$g_raw, 8), -8)
f5$display_label <- ifelse(is.finite(f5$g_raw), sprintf("%.1f", f5$g_raw), "NA")
f5$significant <- is.finite(f5$BH_global_family) & f5$BH_global_family < 0.10
f5$fontface <- ifelse(f5$significant, "bold", "plain")
f5$text_color <- if (use_v5) {
  ifelse(is.finite(f5$g_display) & f5$g_display < 2.5, paper, ink)
} else {
  ifelse(is.finite(f5$g_display) & abs(f5$g_display) >= 4.5, paper, ink)
}
f5$text_color[!is.finite(f5$g_display)] <- soft_ink

p5 <- ggplot(f5, aes(contrast_label, activity_key, fill = g_display)) +
  geom_tile(color = paper, linewidth = 0.40) +
  geom_text(aes(label = display_label, color = text_color, fontface = fontface),
            family = font_family, size = 2.22, show.legend = FALSE) +
  facet_grid(rows = vars(family), scales = "free_y", space = "free_y", switch = "y") +
  scale_color_identity() +
  scale_y_discrete(labels = activity_labels) +
  effect_fill_scale(limits = c(-8, 8), breaks = c(-8, -4, 0, 4, 8),
                    name = "Hedges g\n(color clipped at +/-8)") +
  labs(x = NULL, y = NULL) +
  theme_jtm(8.2) +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(size = 7.4, face = "bold", lineheight = 0.95),
    axis.text.y = element_text(size = 7.2),
    strip.placement = "outside", strip.text.y.left = element_text(angle = 90),
    panel.spacing.y = unit(2.0, "mm"),
    legend.position = "bottom",
    legend.margin = margin(1, 0, 0, 0, unit = "pt")
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = unit(42, "mm"), barheight = unit(3, "mm")))
f5_stem <- if (use_v4 || use_v5) {
  "G23_F05_perturbation_activity_heatmap_numeric_supplement"
} else {
  "G23_F05_perturbation_activity_heatmap_publication"
}
save_triplet(p5, f5_stem, 170, 148)
write.table(f5, file.path(out_dir, "G23_F05_display_source.tsv"), sep = "\t",
            quote = use_v4 || use_v5, row.names = FALSE)

# ---------------------------------------------------------------------------
# Deterministic visual-only audit and provenance.
# ---------------------------------------------------------------------------
input_files <- file.path(src_dir, paste0("gate23_G23_F0", 1:5, "_source.tsv"))
manuscript_files <- list.files(
  fig_dir, pattern = "^G23_F0[1-5].*\\.(pdf|png|tiff)$", full.names = TRUE
)
manuscript_files <- manuscript_files[
  !grepl("palette_comparison|accessibility_proof", basename(manuscript_files))
]
expected_rows <- c(nrow(f1), nrow(f2), nrow(f3), nrow(f4), nrow(f5))
raw_rows <- c(
  nrow(read_frozen("G23_F01")), nrow(read_frozen("G23_F02")),
  nrow(unique(read_frozen("G23_F03")[, c("module", "direction", "module_size",
                                           "Zsummary", "medianRank", "primary_direction")])),
  nrow(read_frozen("G23_F04")), nrow(read_frozen("G23_F05"))
)
row_retention_pass <- c(expected_rows[1:4] == raw_rows[1:4],
                        sum(!is.na(f5$source_row)) == raw_rows[5])
qc <- data.frame(
  check = c(
    paste0("G23_F0", 1:5, "_all_frozen_rows_retained"),
    "G23_F01_raw_effects_unchanged", "G23_F02_raw_effects_unchanged",
    "G23_F03_raw_statistics_unchanged", "G23_F04_raw_effects_unchanged",
    "G23_F05_raw_effects_unchanged", "G23_F05_missing_cells_explicitly_tiled",
    "G23_F05_color_cap_is_symmetric",
    if (use_v4 || use_v5) "all_18_publication_files_exist" else
      "all_15_publication_files_exist"
  ),
  pass = c(
    row_retention_pass,
    identical(f1$hedges_g, read_frozen("G23_F01")$hedges_g),
    identical(f2$hedges_g, read_frozen("G23_F02")$hedges_g),
    all(f3$Zsummary == unique(read_frozen("G23_F03")[, c("module", "direction", "module_size",
                                                          "Zsummary", "medianRank", "primary_direction")])$Zsummary),
    identical(f4$g, read_frozen("G23_F04")$g),
    identical(f5$g_raw[order(f5$source_row, na.last = NA)],
              f5_raw$hedges_g_treatment_minus_control),
    nrow(f5) == 180 && sum(is.na(f5$source_row)) == 8,
    max(f5$g_display, na.rm = TRUE) == 8 && min(f5$g_display, na.rm = TRUE) == -8,
    length(manuscript_files) == if (use_v4 || use_v5) 18 else 15
  )
)
version_tag <- if (use_v5) "v5" else if (use_v4) "v4" else "v2"
write.table(qc, file.path(out_dir, paste0("gate23_publication_", version_tag, "_qc.tsv")), sep = "\t",
            quote = FALSE, row.names = FALSE)

fig_files <- sort(manuscript_files)
manifest <- data.frame(
  figure_id = sub("^(G23_F[0-9]{2}).*$", "\\1", basename(fig_files)),
  file = basename(fig_files),
  format = sub("^.*\\.", "", basename(fig_files)),
  bytes = file.info(fig_files)$size,
  sha256 = vapply(fig_files, digest, character(1), algo = "sha256", file = TRUE),
  contract = if (use_v5) "config/gate23_publication_figure_contract_v5.tsv" else
    if (use_v4) "config/gate23_publication_figure_contract_v4.tsv" else
      "config/gate23_publication_figure_contract_v2.tsv",
  analysis_values_changed = FALSE,
  status = if (use_v5) "PUBLICATION_REDRAW_V5_NATURE_CANCER_SARCOMA" else
    if (use_v4) "PUBLICATION_REDRAW_V4_UAN_RDBU" else
      "PUBLICATION_REDRAW_V2"
)
write.table(manifest, file.path(out_dir, paste0("gate23_publication_", version_tag, "_manifest.tsv")), sep = "\t",
            quote = FALSE, row.names = FALSE)

input_manifest <- data.frame(
  file = sub(paste0("^", root, "/"), "", input_files),
  bytes = file.info(input_files)$size,
  sha256 = vapply(input_files, digest, character(1), algo = "sha256", file = TRUE)
)
write.table(input_manifest, file.path(out_dir, paste0("gate23_publication_", version_tag,
                                                     "_input_fingerprints.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

stopifnot(all(qc$pass))
cat(if (use_v5) "GATE23_PUBLICATION_V5_READY" else
      if (use_v4) "GATE23_PUBLICATION_V4_READY" else "GATE23_PUBLICATION_V2_READY",
    nrow(manifest), "files;", nrow(qc), "QC checks passed\n")
