#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(jsonlite)
  library(digest)
})
options(stringsAsFactors = FALSE)

root <- normalizePath(".", mustWork = TRUE)
res <- file.path(root, "results/wave78_cross_cohort_transcriptome_concordance")
required <- c(
  "wave78_input_fingerprints.tsv", "wave78_frozen_gene_universe.tsv.gz",
  "wave78_cohort_gene_effects.tsv.gz", "wave78_external_patient_bootstrap.tsv.gz",
  "wave78_external_label_permutations.tsv.gz", "wave78_effect_concordance_metrics.tsv",
  "wave78_RRHO_four_quadrant_grid.tsv.gz", "wave78_RRHO_summary.tsv",
  "wave78_RRHO_hotspot_summary.tsv", "wave78_RRHO_hotspot_genes.tsv",
  "wave78_RRHO_hotspot_hallmark_enrichment.tsv", "wave78_thresholded_DE_overlap.tsv",
  "wave78_decision_gate.json", "wave78_environment.json", "wave78_status.txt",
  "wave78_progress.txt", "wave78_output_manifest.tsv"
)
stopifnot(dir.exists(res), all(file.exists(file.path(res, required))))

universe <- read.delim(gzfile(file.path(res, "wave78_frozen_gene_universe.tsv.gz")), check.names = FALSE)
effects <- read.delim(gzfile(file.path(res, "wave78_cohort_gene_effects.tsv.gz")), check.names = FALSE)
boot <- read.delim(gzfile(file.path(res, "wave78_external_patient_bootstrap.tsv.gz")), check.names = FALSE)
perm <- read.delim(gzfile(file.path(res, "wave78_external_label_permutations.tsv.gz")), check.names = FALSE)
concordance <- read.delim(file.path(res, "wave78_effect_concordance_metrics.tsv"), check.names = FALSE)
rrho <- read.delim(gzfile(file.path(res, "wave78_RRHO_four_quadrant_grid.tsv.gz")), check.names = FALSE)
rrho_summary <- read.delim(file.path(res, "wave78_RRHO_summary.tsv"), check.names = FALSE)
hot <- read.delim(file.path(res, "wave78_RRHO_hotspot_summary.tsv"), check.names = FALSE)
enrich <- read.delim(file.path(res, "wave78_RRHO_hotspot_hallmark_enrichment.tsv"), check.names = FALSE)
threshold <- read.delim(file.path(res, "wave78_thresholded_DE_overlap.tsv"), check.names = FALSE)
decision <- fromJSON(file.path(res, "wave78_decision_gate.json"))
manifest <- read.delim(file.path(res, "wave78_output_manifest.tsv"), check.names = FALSE)

checks <- data.frame(check = character(), observed = character(), expected = character(), pass = logical())
add <- function(name, observed, expected, pass) {
  checks <<- rbind(checks, data.frame(check = name, observed = as.character(observed),
                                     expected = as.character(expected), pass = isTRUE(pass)))
}
add("universe_rows", nrow(universe), 14530, nrow(universe) == 14530L)
add("effects_rows", nrow(effects), 29060, nrow(effects) == 29060L)
add("effects_cohorts", paste(sort(unique(effects$cohort)), collapse = ";"),
    "E-MTAB-7264;GSE299759", identical(sort(unique(effects$cohort)), c("E-MTAB-7264", "GSE299759")))
add("bootstrap_rows", nrow(boot), 8000, nrow(boot) == 8000L)
add("bootstrap_iterations", length(unique(boot$iteration)), 2000, length(unique(boot$iteration)) == 2000L)
add("permutation_rows", nrow(perm), 4000, nrow(perm) == 4000L)
add("permutation_iterations", length(unique(perm$iteration)), 1000, length(unique(perm$iteration)) == 1000L)
add("concordance_strata", nrow(concordance), 4, nrow(concordance) == 4L)
add("rrho_universes", length(unique(rrho$universe)), 2, length(unique(rrho$universe)) == 2L)
add("rrho_quadrants", paste(sort(unique(rrho$quadrant)), collapse = ";"), "DD;DU;UD;UU",
    identical(sort(unique(rrho$quadrant)), c("DD", "DU", "UD", "UU")))
add("rrho_summary_rows", nrow(rrho_summary), 2, nrow(rrho_summary) == 2L)
add("hotspot_rows", nrow(hot), 8, nrow(hot) == 8L)
add("hallmark_enrichment_rows", nrow(enrich), 400, nrow(enrich) == 400L)
add("threshold_overlap_rows", nrow(threshold), 2, nrow(threshold) == 2L)
add("decision_status", decision$status, "WAVE78_COMPLETE_POST_EXTERNAL_TRANSCRIPTOME_AUDIT",
    identical(decision$status, "WAVE78_COMPLETE_POST_EXTERNAL_TRANSCRIPTOME_AUDIT"))
add("decision_allowed", decision$decision,
    "BROAD_TRANSCRIPTOME_CONCORDANCE|CELL_CYCLE_DOMINANT_CONCORDANCE|NO_DEMONSTRATED_CONCORDANCE|MIXED_CONCORDANCE",
    decision$decision %in% c("BROAD_TRANSCRIPTOME_CONCORDANCE", "CELL_CYCLE_DOMINANT_CONCORDANCE",
                             "NO_DEMONSTRATED_CONCORDANCE", "MIXED_CONCORDANCE"))
add("finite_primary_metrics", sum(is.finite(concordance$spearman_rho)) + sum(is.finite(rrho_summary$same_direction_statistic)),
    6, all(is.finite(concordance$spearman_rho)) && all(is.finite(rrho_summary$same_direction_statistic)))
add("probabilities_in_range", TRUE, TRUE,
    all(concordance$rho_permutation_p_one_sided > 0 & concordance$rho_permutation_p_one_sided <= 1) &&
      all(rrho_summary$empirical_same_direction_p > 0 & rrho_summary$empirical_same_direction_p <= 1))
add("no_provisional_marker", !any(grepl("provisional", readLines(file.path(res, "wave78_status.txt")), ignore.case = TRUE)),
    TRUE, !any(grepl("provisional", readLines(file.path(res, "wave78_status.txt")), ignore.case = TRUE)))

# Verify manifest hashes for every pre-manifest output.
hash_ok <- vapply(seq_len(nrow(manifest)), function(i) {
  p <- file.path(res, manifest$file[i])
  file.exists(p) && identical(digest(p, file = TRUE, algo = "sha256"), manifest$sha256[i])
}, logical(1))
add("manifest_hashes", sum(hash_ok), nrow(manifest), all(hash_ok))

write.table(checks, file.path(res, "wave78_verification.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(checks$pass))
cat("WAVE78_VERIFIED\n")

