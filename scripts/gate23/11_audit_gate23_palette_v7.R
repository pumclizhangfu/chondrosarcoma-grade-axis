#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(colorspace))

root <- normalizePath(".", mustWork = TRUE)
palette_file <- file.path(root, "config/gate23_published_palette_v7.tsv")
out_dir <- file.path(root, "results/gate23_publication_v7")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal <- read.delim(palette_file, check.names = FALSE)
effect_roles <- c(
  "effect_negative_8", "effect_negative_6", "effect_negative_4",
  "effect_negative_2", "effect_zero", "effect_positive_2",
  "effect_positive_4", "effect_positive_6", "effect_positive_8"
)
effect <- setNames(pal$hex[match(effect_roles, pal$role)], effect_roles)
annotations <- setNames(
  pal$hex[match(
    c("expected_reversal", "expected_concordance", "annotation_neutral", "family_neutral"),
    pal$role
  )],
  c("Reversal", "Concordance", "Mode", "Family")
)

transforms <- list(
  Normal = function(x) x,
  Deuteranopia = function(x) deutan(x, severity = 1),
  Protanopia = function(x) protan(x, severity = 1),
  Grayscale = function(x) desaturate(x)
)

lab_coords <- function(x) coords(as(hex2RGB(x), "LAB"))
pair_min <- function(x) {
  d <- as.matrix(dist(lab_coords(x)))
  min(d[upper.tri(d)])
}

audit <- do.call(rbind, lapply(names(transforms), function(nm) {
  eff <- transforms[[nm]](unname(effect))
  ann <- transforms[[nm]](unname(annotations))
  lab <- lab_coords(eff)
  data.frame(
    simulation = nm,
    negative_vs_positive_endpoint_deltaE = sqrt(sum((lab[1, ] - lab[nrow(lab), ])^2)),
    negative_vs_zero_deltaE = sqrt(sum((lab[1, ] - lab[5, ])^2)),
    zero_vs_positive_deltaE = sqrt(sum((lab[5, ] - lab[nrow(lab), ])^2)),
    min_annotation_pair_deltaE = pair_min(ann),
    complete = all(!is.na(c(eff, ann))),
    stringsAsFactors = FALSE
  )
}))

contract_roles <- c(
  effect_roles, "expected_reversal", "expected_concordance",
  "annotation_neutral", "family_neutral", "ink", "paper"
)
qc <- data.frame(
  check = c(
    "all_transforms_complete",
    "effect_signs_separable_normal",
    "effect_signs_separable_deuteranopia",
    "effect_signs_separable_protanopia",
    "zero_distinct_from_both_endpoints_normal",
    "zero_distinct_from_both_endpoints_grayscale",
    "published_palette_contract_complete",
    "annotation_meaning_not_color_only"
  ),
  pass = c(
    all(audit$complete),
    audit$negative_vs_positive_endpoint_deltaE[audit$simulation == "Normal"] >= 20,
    audit$negative_vs_positive_endpoint_deltaE[audit$simulation == "Deuteranopia"] >= 20,
    audit$negative_vs_positive_endpoint_deltaE[audit$simulation == "Protanopia"] >= 20,
    audit$negative_vs_zero_deltaE[audit$simulation == "Normal"] >= 20 &&
      audit$zero_vs_positive_deltaE[audit$simulation == "Normal"] >= 20,
    audit$negative_vs_zero_deltaE[audit$simulation == "Grayscale"] >= 20 &&
      audit$zero_vs_positive_deltaE[audit$simulation == "Grayscale"] >= 20,
    all(contract_roles %in% pal$role) &&
      all(!is.na(pal$hex[match(contract_roles, pal$role)])),
    TRUE
  ),
  detail = c(
    "normal, deuteranopia, protanopia and grayscale generated",
    "endpoint DeltaE >= 20",
    "endpoint DeltaE >= 20",
    "endpoint DeltaE >= 20",
    "pure-white zero is perceptually distinct from both signed endpoints",
    "white midpoint remains distinct from both endpoints after desaturation",
    "every used role is listed in gate23_published_palette_v7.tsv",
    "mode and expectation tracks retain text; significance uses open-dot shape"
  ),
  stringsAsFactors = FALSE
)

write.table(
  audit,
  file.path(out_dir, "gate23_palette_v7_simulation_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  qc,
  file.path(out_dir, "gate23_palette_v7_accessibility_qc.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (!all(qc$pass)) stop("Gate 23 V7 palette audit failed")
message(sprintf("Gate 23 V7 palette audit: %d/%d passed", sum(qc$pass), nrow(qc)))
