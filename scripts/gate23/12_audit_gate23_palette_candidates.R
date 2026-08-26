#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(RColorBrewer)
  library(colorspace)
})

root <- normalizePath(".", mustWork = TRUE)
out_dir <- file.path(root, "results/gate23_palette_candidates")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

spec <- data.frame(
  variant = c("brbg", "puor", "prgn"),
  brewer = c("BrBG", "PuOr", "PRGn"),
  stringsAsFactors = FALSE
)
transforms <- list(
  Normal = function(x) x,
  Deuteranopia = function(x) deutan(x, severity = 1),
  Protanopia = function(x) protan(x, severity = 1),
  Grayscale = function(x) desaturate(x)
)
lab_coords <- function(x) coords(as(hex2RGB(x), "LAB"))

metrics <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) {
  cols <- rev(RColorBrewer::brewer.pal(11, spec$brewer[i]))
  cols[6] <- "#FFFFFF"
  do.call(rbind, lapply(names(transforms), function(nm) {
    sim <- transforms[[nm]](cols)
    lab <- lab_coords(sim)
    data.frame(
      variant = spec$variant[i],
      palette = spec$brewer[i],
      simulation = nm,
      endpoint_deltaE = sqrt(sum((lab[1, ] - lab[11, ])^2)),
      negative_vs_zero_deltaE = sqrt(sum((lab[1, ] - lab[6, ])^2)),
      zero_vs_positive_deltaE = sqrt(sum((lab[6, ] - lab[11, ])^2)),
      complete = all(!is.na(sim)),
      stringsAsFactors = FALSE
    )
  }))
}))

qc <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) {
  x <- metrics[metrics$variant == spec$variant[i], ]
  data.frame(
    variant = spec$variant[i],
    palette = spec$brewer[i],
    all_transforms_complete = all(x$complete),
    signs_separable_normal = x$endpoint_deltaE[x$simulation == "Normal"] >= 20,
    signs_separable_deuteranopia = x$endpoint_deltaE[x$simulation == "Deuteranopia"] >= 20,
    signs_separable_protanopia = x$endpoint_deltaE[x$simulation == "Protanopia"] >= 20,
    zero_distinct_normal =
      x$negative_vs_zero_deltaE[x$simulation == "Normal"] >= 20 &&
      x$zero_vs_positive_deltaE[x$simulation == "Normal"] >= 20,
    zero_distinct_grayscale =
      x$negative_vs_zero_deltaE[x$simulation == "Grayscale"] >= 20 &&
      x$zero_vs_positive_deltaE[x$simulation == "Grayscale"] >= 20,
    stringsAsFactors = FALSE
  )
}))
qc$pass <- apply(qc[, 3:8], 1, all)

write.table(
  metrics,
  file.path(out_dir, "gate23_palette_candidate_simulation_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  qc,
  file.path(out_dir, "gate23_palette_candidate_accessibility_qc.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (!all(qc$pass)) stop("At least one Gate 23 palette candidate failed accessibility QC")
message(sprintf("Gate 23 palette candidates: %d/%d passed", sum(qc$pass), nrow(qc)))
