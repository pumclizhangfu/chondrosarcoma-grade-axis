#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(survival)
  library(png)
})

options(stringsAsFactors = FALSE)
root <- normalizePath(".", mustWork = TRUE)
res <- file.path(root, "results", "gate15")
fig <- file.path(root, "figures", "gate15")
expr_file <- file.path(root, "results", "gate4", "emtab7264_rma_unambiguous_gene_matrix.tsv.gz")
xlsx_file <- file.path(root, "data", "reference", "published_source", "Nicolle2019_Supplementary_Data_1.xlsx")
core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")

audits <- list()
add_audit <- function(id, pass, observed, expected) {
  audits[[length(audits) + 1L]] <<- data.frame(
    audit_id = id, pass = isTRUE(pass), observed = as.character(observed), expected = as.character(expected)
  )
}

tmp <- tempfile(fileext = ".xlsx")
stopifnot(file.copy(xlsx_file, tmp, overwrite = TRUE))
clin <- as.data.frame(read_excel(tmp, sheet = "MOMsamples"))
unlink(tmp)
expr <- read.delim(gzfile(expr_file), check.names = FALSE)
rownames(expr) <- expr$gene_symbol

g23 <- clin[clin$Histology %in% c("G2", "G3"), , drop = FALSE]
mat <- as.matrix(expr[core12, g23$sampleID, drop = FALSE])
storage.mode(mat) <- "double"
z <- t(scale(t(mat)))
score <- colMeans(z)
g23$core12_score <- score[match(g23$sampleID, names(score))]
g23$core12_group <- ifelse(g23$core12_score > median(score), "High", "Low")
ana <- g23[!is.na(g23$OS.delay) & !is.na(g23$OS.event), , drop = FALSE]
ana$core12_sd <- as.numeric(scale(ana$core12_score))
ana$grade <- factor(ana$Histology, levels = c("G2", "G3"))

fit_score <- coxph(Surv(OS.delay, OS.event) ~ core12_sd, data = ana, ties = "efron", x = TRUE)
fit_grade <- coxph(Surv(OS.delay, OS.event) ~ grade, data = ana, ties = "efron", x = TRUE)
s_score <- summary(fit_score)
s_grade <- summary(fit_grade)
zph_score <- cox.zph(fit_score, transform = "km")$table[1, "p"]

primary <- read.delim(file.path(res, "gate15_primary_and_grade_cox.tsv"), check.names = FALSE)
genes <- read.delim(file.path(res, "gate15_secondary_gene_cox.tsv"), check.names = FALSE)
genomics <- read.delim(file.path(res, "gate15_clinical_genomic_cox.tsv"), check.names = FALSE)
population <- read.delim(gzfile(file.path(res, "gate15_analysis_population.tsv.gz")), check.names = FALSE)
km <- read.delim(file.path(res, "gate15_km_summary.tsv"), check.names = FALSE)
ph <- read.delim(file.path(res, "gate15_ph_diagnostics.tsv"), check.names = FALSE)
manifest <- read.delim(file.path(res, "gate15_figure_provenance_manifest.tsv"), check.names = FALSE)

add_audit("A01_frozen_g23_n", nrow(g23) == 56L, nrow(g23), 56)
add_audit("A02_survival_complete_n", nrow(ana) == 49L, nrow(ana), 49)
add_audit("A03_death_events", sum(ana$OS.event) == 12L, sum(ana$OS.event), 12)
add_audit("A04_population_sample_alignment", identical(sort(population$sampleID), sort(ana$sampleID)),
          length(intersect(population$sampleID, ana$sampleID)), 49)
score_delta <- max(abs(population$core12_score[match(ana$sampleID, population$sampleID)] - ana$core12_score))
add_audit("A05_score_exact_replay", score_delta < 1e-12, format(score_delta, scientific = TRUE), "<1e-12")

out_score <- primary[primary$variable == "core12_score", ]
out_grade <- primary[primary$variable == "grade", ]
hr_score_delta <- abs(out_score$hr - unname(s_score$conf.int[1, "exp(coef)"]))
p_score_delta <- abs(out_score$p - unname(s_score$coefficients[1, "Pr(>|z|)"]))
hr_grade_delta <- abs(out_grade$hr - unname(s_grade$conf.int[1, "exp(coef)"]))
add_audit("A06_primary_hr_replay", hr_score_delta < 1e-10, format(hr_score_delta, scientific = TRUE), "<1e-10")
add_audit("A07_primary_p_replay", p_score_delta < 1e-10, format(p_score_delta, scientific = TRUE), "<1e-10")
add_audit("A08_grade_hr_replay", hr_grade_delta < 1e-10, format(hr_grade_delta, scientific = TRUE), "<1e-10")

out_ph <- ph[ph$family == "primary" & ph$variable == "core12_score" & ph$term != "GLOBAL", ]
add_audit("A09_ph_replay", nrow(out_ph) == 1L && abs(out_ph$p - zph_score) < 1e-10,
          if (nrow(out_ph) == 1L) out_ph$p else NA, zph_score)
add_audit("A10_gene_family_complete", setequal(genes$variable, core12) && nrow(genes) == 12L,
          paste(sort(genes$variable), collapse = ","), paste(sort(core12), collapse = ","))
add_audit("A11_gene_bh_count", sum(genes$p_bh < 0.05, na.rm = TRUE) == 12L,
          sum(genes$p_bh < 0.05, na.rm = TRUE), 12)
add_audit("A12_genomic_family_complete", setequal(genomics$variable, c("IDH", "COL2A1", "TP53", "CDKN2A")),
          paste(sort(genomics$variable), collapse = ","), "CDKN2A,COL2A1,IDH,TP53")
add_audit("A13_no_genomic_fdr_support", sum(genomics$p_bh < 0.05, na.rm = TRUE) == 0L,
          sum(genomics$p_bh < 0.05, na.rm = TRUE), 0)

low_n <- sum(ana$core12_group == "Low")
high_n <- sum(ana$core12_group == "High")
km_low <- as.numeric(km$value[km$metric == "low_n"])
km_high <- as.numeric(km$value[km$metric == "high_n"])
add_audit("A14_frozen_median_group_counts", km_low == low_n && km_high == high_n,
          paste(km_low, km_high, sep = "/"), paste(low_n, high_n, sep = "/"))

expected_files <- file.path(fig, manifest$file)
add_audit("A15_all_manifest_figures_exist", all(file.exists(expected_files)) && all(file.info(expected_files)$size > 1000),
          sum(file.exists(expected_files) & file.info(expected_files)$size > 1000), nrow(manifest))
add_audit("A16_all_figures_have_published_provenance",
          all(nzchar(manifest$published_source)) && all(nzchar(manifest$source_panel)) &&
            all(manifest$status == "GENERATED_BY_LOCKED_CONTRACT"),
          sum(nzchar(manifest$published_source) & nzchar(manifest$source_panel)), nrow(manifest))

rgb_present <- function(path, hex, tolerance = 1 / 255 + 1e-8) {
  im <- readPNG(path)
  target <- as.numeric(col2rgb(hex)) / 255
  pix <- matrix(im[, , 1:3], ncol = 3)
  any(rowSums(abs(sweep(pix, 2, target, "-"))) <= tolerance)
}
km_png <- file.path(fig, "G15_F01_core12_km.png")
heat_png <- file.path(fig, "G15_F04_clinical_alteration_heatmap.png")
palette_ok <- rgb_present(km_png, "#1F78B4") && rgb_present(km_png, "#E31A1C") &&
  rgb_present(heat_png, "#238B45") && rgb_present(heat_png, "#6A51A3") &&
  rgb_present(heat_png, "#80B1D3")
add_audit("A17_published_palette_pixels_present", palette_ok, palette_ok,
          "Nicolle Fig.4 blue/red/green/purple/light-blue exact RGB present")

status <- trimws(readLines(file.path(res, "gate15_status.txt"), warn = FALSE)[1])
add_audit("A18_status_matches_primary", identical(status, "PASS_PRIMARY_EXPLORATORY_LOW_EVENTS") && out_score$p < 0.05,
          paste(status, out_score$p, sep = ";"), "PASS_PRIMARY_EXPLORATORY_LOW_EVENTS;P<0.05")

audit <- do.call(rbind, audits)
write.table(audit, file.path(res, "gate15_independent_replay_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Gate 15 independent replay:", sum(audit$pass), "/", nrow(audit), "passed\n")
if (!all(audit$pass)) {
  print(audit[!audit$pass, , drop = FALSE])
  quit(status = 1)
}

