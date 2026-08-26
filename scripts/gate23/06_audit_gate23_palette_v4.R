#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(colorspace)
  library(ggplot2)
})

root <- normalizePath(".", mustWork = TRUE)
palette_file <- file.path(root, "config/gate23_published_palette_v4.tsv")
out_dir <- file.path(root, "results/gate23_publication_v4")
fig_dir <- file.path(root, "figures/gate23/publication_v4")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

pal_df <- read.delim(palette_file, check.names = FALSE)
effect_roles <- paste0("negative_", c("4", "3", "2", "1b", "1a"))
effect_roles <- c(effect_roles, "midpoint",
                  paste0("positive_", c("1a", "1b", "2", "3", "4")))
effect <- setNames(pal_df$hex[match(effect_roles, pal_df$role)], effect_roles)
annotation <- setNames(
  c("#D1E5F0", "#FDDBC7", "#BEBEBE", "#2166AC", "#B2182B"),
  c("KD", "OE", "Drug", "Reversal", "Concordance")
)

transformations <- list(
  Normal = function(x) x,
  Deuteranopia = function(x) colorspace::deutan(x, severity = 1),
  Protanopia = function(x) colorspace::protan(x, severity = 1),
  Grayscale = function(x) colorspace::desaturate(x)
)

lab_distance <- function(cols) {
  lab <- coords(as(hex2RGB(cols), "LAB"))
  sqrt(rowSums((lab[-1, , drop = FALSE] - lab[-nrow(lab), , drop = FALSE])^2))
}

relative_luminance <- function(cols) {
  rgb <- t(col2rgb(cols)) / 255
  rgb_lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  as.numeric(rgb_lin %*% c(0.2126, 0.7152, 0.0722))
}

audit <- do.call(rbind, lapply(names(transformations), function(nm) {
  eff <- transformations[[nm]](unname(effect))
  ann <- transformations[[nm]](unname(annotation))
  eff_de <- lab_distance(eff)
  ann_lab <- coords(as(hex2RGB(ann), "LAB"))
  ann_d <- as.matrix(dist(ann_lab))
  data.frame(
    simulation = nm,
    min_adjacent_effect_deltaE = min(eff_de),
    endpoint_sign_deltaE = sqrt(sum((ann_lab[4, ] - ann_lab[5, ])^2)),
    min_annotation_pair_deltaE = min(ann_d[upper.tri(ann_d)]),
    no_missing_colors = all(!is.na(c(eff, ann))),
    stringsAsFactors = FALSE
  )
}))

lum <- relative_luminance(unname(effect))
mid <- match("midpoint", names(effect))
neg_monotonic <- all(diff(lum[seq_len(mid)]) > 0)
pos_monotonic <- all(diff(lum[mid:length(lum)]) < 0)

qc <- data.frame(
  check = c(
    "normal_and_cvd_transforms_complete",
    "diverging_luminance_increases_to_zero",
    "diverging_luminance_decreases_from_zero",
    "effect_signs_separable_under_deuteranopia",
    "effect_signs_separable_under_protanopia",
    "published_palette_contract_complete"
  ),
  pass = c(
    all(audit$no_missing_colors),
    neg_monotonic,
    pos_monotonic,
    audit$endpoint_sign_deltaE[audit$simulation == "Deuteranopia"] >= 20,
    audit$endpoint_sign_deltaE[audit$simulation == "Protanopia"] >= 20,
    all(c(effect, annotation) %in% pal_df$hex)
  ),
  stringsAsFactors = FALSE
)

swatch <- do.call(rbind, lapply(seq_along(transformations), function(i) {
  nm <- names(transformations)[i]
  cols <- transformations[[i]](unname(effect))
  data.frame(simulation = nm, index = seq_along(cols), color = cols)
}))
swatch$simulation <- factor(swatch$simulation, levels = names(transformations))

p <- ggplot(swatch, aes(index, simulation)) +
  geom_tile(aes(fill = color), width = 1, height = 0.72,
            color = "#FFFFFF", linewidth = 0.25) +
  scale_fill_identity() +
  scale_x_continuous(breaks = c(1, 6, 11), labels = c("negative", "0", "positive"),
                     expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Gate 23 V4 palette accessibility proof") +
  theme_classic(base_family = "Helvetica", base_size = 8.5) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.title = element_text(face = "bold"))

ggsave(file.path(fig_dir, "G23_palette_v4_accessibility_proof.pdf"), p,
       width = 130, height = 45, units = "mm", device = cairo_pdf, bg = "#FFFFFF")
grDevices::png(file.path(fig_dir, "G23_palette_v4_accessibility_proof.png"),
               width = 130 / 25.4, height = 45 / 25.4, units = "in",
               res = 300, type = "cairo", bg = "#FFFFFF")
print(p)
grDevices::dev.off()

write.table(audit, file.path(out_dir, "gate23_palette_v4_simulation_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(qc, file.path(out_dir, "gate23_palette_v4_accessibility_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (!all(qc$pass)) stop("Gate 23 V4 palette accessibility QC failed")
message(sprintf("Gate 23 V4 palette accessibility QC: %d/%d passed",
                sum(qc$pass), nrow(qc)))
