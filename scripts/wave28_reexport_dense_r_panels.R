#!/usr/bin/env Rscript

# Re-export the dense S16A and S19B-U sources at their final JTM panel sizes.
# Frozen data, plot grammars, ordering, statistics and palettes are unchanged.

options(stringsAsFactors = FALSE, scipen = 999)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]))
root <- normalizePath(file.path(dirname(script_path), ".."))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(digest)
})

out <- file.path(root, "results/jtm_supplementary_wave28/reexports")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Figure S16A: Nicolle et al. small-multiple deconvolution grammar.
box_file <- file.path(root, "results/gate19/gate19_bulk_boxplot_source.tsv")
box <- fread(box_file)
stopifnot(nrow(box) > 0L, all(c("grade", "score_z", "consensus_population", "cohort", "method") %in% names(box)))
box[, grade := factor(grade, levels = c("G2", "G3"))]

p16a <- ggplot(box, aes(grade, score_z, fill = grade)) +
  geom_boxplot(
    width = 0.58, color = "#000000", linewidth = 0.38,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12, shape = 21, color = "#000000", size = 0.52,
    stroke = 0.12, alpha = 0.65
  ) +
  scale_fill_manual(values = c(G2 = "#1F78B4", G3 = "#E31A1C"), guide = "none") +
  facet_grid(consensus_population ~ cohort + method, scales = "free_y") +
  labs(x = NULL, y = "Within-panel standardized abundance/enrichment") +
  theme_classic(base_size = 7.2) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(size = 5.8, face = "bold"),
    strip.text.y = element_text(size = 5.5),
    axis.text.x = element_text(size = 6.1),
    axis.text.y = element_text(size = 5.1),
    axis.title.y = element_text(size = 6.5),
    panel.spacing.x = unit(1.4, "mm"),
    panel.spacing.y = unit(1.1, "mm"),
    plot.margin = margin(3, 4, 3, 3, unit = "mm")
  )

s16_pdf <- file.path(out, "S16_A_bulk_TME_grade_boxplots_finalsize.pdf")
ggsave(s16_pdf, p16a, width = 164, height = 210, units = "mm", device = cairo_pdf, bg = "white")

# Figure S19B-U: compact paired regional association scatter grammar.
summary_file <- file.path(root, "results/gate14/gate14_coloc_summary.tsv")
harmonized_file <- file.path(root, "results/gate14/gate14_coloc_harmonized_regions.tsv.gz")
palette_file <- file.path(root, "config/gate14_published_palette.tsv")
coloc_summary <- fread(summary_file)
harmonized <- fread(harmonized_file)
palette <- fread(palette_file)
pcol <- setNames(palette$hex, palette$palette_id)

eligible <- coloc_summary[
  n_overlap >= 100L & coloc_status %chin% c("COLOC_PASS", "COLOC_FAIL")
]
stopifnot(nrow(eligible) == 20L)

make_compact_regional <- function(pair, dat) {
  q_lead <- dat[which.min(qtl_p), snp_key]
  y_lead <- dat[which.min(outcome_p), snp_key]
  qdat <- dat[, .(
    position, snp_key, trait = "Exposure cis-eQTL",
    neglog10p = -log10(pmax(qtl_p, 1e-300)),
    highlight = snp_key == q_lead,
    highlight_color = pcol[["XU2025_scatter_blue"]]
  )]
  ydat <- dat[, .(
    position, snp_key, trait = "FinnGen\nchondrosarcoma",
    neglog10p = -log10(pmax(outcome_p, 1e-300)),
    highlight = snp_key == y_lead,
    highlight_color = pcol[["XU2025_scatter_green"]]
  )]
  plot_dat <- rbind(qdat, ydat)
  plot_dat[, trait := factor(
    trait, levels = c("Exposure cis-eQTL", "FinnGen\nchondrosarcoma")
  )]
  ggplot(plot_dat, aes(x = position / 1e6, y = neglog10p)) +
    geom_point(color = pcol[["XU2025_text"]], alpha = 0.42, size = 0.34) +
    geom_point(
      data = plot_dat[highlight == TRUE], aes(color = highlight_color),
      alpha = 1, size = 1.18
    ) +
    scale_color_identity() +
    facet_grid(trait ~ ., scales = "free_y") +
    labs(
      title = paste0(pair$gene_symbol, " - ", pair$tissue),
      subtitle = sprintf(
        "n=%d; PP.H4=%.3f\nH4/(H3+H4)=%.3f; %s",
        pair$n_overlap, pair$PP.H4, pair$H4_over_H3_H4, pair$coloc_status
      ),
      x = paste0("Chromosome ", dat$chromosome[[1]], " position (Mb)"),
      y = expression(-log[10](italic(P)))
    ) +
    theme_gray(base_size = 7.2) +
    theme(
      panel.background = element_rect(
        fill = pcol[["XU2025_scatter_canvas"]], color = NA
      ),
      plot.background = element_rect(fill = pcol[["XU2025_canvas"]], color = NA),
      strip.background = element_rect(
        fill = pcol[["XU2025_forest_band"]], color = NA
      ),
      strip.text = element_text(
        color = pcol[["XU2025_text"]], face = "bold", size = 6.2
      ),
      plot.title = element_text(face = "bold", size = 7.5, margin = margin(b = 0.5)),
      plot.subtitle = element_text(size = 6.2, lineheight = 0.95, margin = margin(b = 1.2)),
      axis.title = element_text(size = 7.3),
      axis.text = element_text(size = 6.2),
      panel.grid.major = element_line(linewidth = 0.24),
      panel.grid.minor = element_line(linewidth = 0.16),
      plot.margin = margin(2.0, 2.0, 1.5, 2.0, unit = "mm")
    )
}

s19_pdf <- file.path(out, "S19_B-U_coloc_regional_scatter_finalsize.pdf")

cairo_pdf(s19_pdf, width = 82 / 25.4, height = 72 / 25.4, onefile = TRUE)
regional_rows <- vector("list", nrow(eligible))
for (index in seq_len(nrow(eligible))) {
  pair <- eligible[index]
  dat <- harmonized[gene_symbol == pair$gene_symbol & tissue == pair$tissue]
  stopifnot(nrow(dat) == pair$n_overlap)
  plot <- make_compact_regional(pair, dat)
  print(plot)
  regional_rows[[index]] <- data.table(
    source_page = index,
    gene_symbol = pair$gene_symbol,
    tissue = pair$tissue,
    n_overlap = pair$n_overlap,
    PP.H4 = pair$PP.H4,
    H4_over_H3_H4 = pair$H4_over_H3_H4,
    coloc_status = pair$coloc_status
  )
}
dev.off()

regional_manifest <- rbindlist(regional_rows)
fwrite(
  regional_manifest,
  file.path(root, "results/jtm_supplementary_wave28/wave28_S19_regional_page_manifest.tsv"),
  sep = "\t"
)

input_files <- c(box_file, summary_file, harmonized_file, palette_file)
manifest <- data.table(
  item = c("S16A", "S19B-U", paste0("input_", basename(input_files))),
  file = c(
    sub(paste0("^", root, "/"), "", s16_pdf),
    sub(paste0("^", root, "/"), "", s19_pdf),
    sub(paste0("^", root, "/"), "", input_files)
  ),
  sha256 = c(
    digest(s16_pdf, algo = "sha256", file = TRUE),
    digest(s19_pdf, algo = "sha256", file = TRUE),
    vapply(input_files, digest, character(1), algo = "sha256", file = TRUE)
  )
)
fwrite(
  manifest,
  file.path(root, "results/jtm_supplementary_wave28/wave28_R_reexport_manifest.tsv"),
  sep = "\t"
)

cat("WAVE28_DENSE_R_REEXPORT_COMPLETE\n")
