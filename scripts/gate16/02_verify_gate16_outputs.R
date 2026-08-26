#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(digest)})
options(stringsAsFactors = FALSE)
root <- normalizePath(".", mustWork = TRUE)
res <- file.path(root, "results/gate16")
fig <- file.path(root, "figures/gate16")
core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")

checks <- list()
add <- function(name, observed, expected, tolerance = 0) {
  pass <- if (is.numeric(observed) && is.numeric(expected)) {
    length(observed) == length(expected) && all(is.finite(observed) == is.finite(expected)) &&
      all(abs(observed[is.finite(observed)] - expected[is.finite(expected)]) <= tolerance)
  } else identical(as.character(observed), as.character(expected))
  checks[[length(checks) + 1L]] <<- data.frame(check = name, observed = paste(observed, collapse = ";"),
                                               expected = paste(expected, collapse = ";"), status = ifelse(pass, "PASS", "FAIL"))
}

pair <- read.delim(file.path(res, "gate16_idat_pair_audit.tsv"))
add("manifest_samples", nrow(pair), 56)
add("eligible_pairs", sum(pair$pair_eligible), 55)
add("only_LY019_ineligible", pair$sample_id[!pair$pair_eligible], "LY019")
qc <- read.delim(file.path(res, "gate16_sample_detection_qc.tsv"))
add("sample_qc_rows", nrow(qc), 55)
add("sample_qc_all_pass", all(qc$pass), TRUE)
pq <- read.delim(file.path(res, "gate16_probe_qc_flow.tsv"))
add("final_probes", pq$n_probes[pq$stage == "final"], 455382)

gene <- read.delim(file.path(res, "gate16_promoter_gene_grade_results.tsv"), check.names = FALSE)
add("core12_complete", sort(gene$gene[gene$family == "core12_primary"]), sort(core12))
add("core_promoter_probe_total", sum(gene$n_promoter_probes[gene$family == "core12_primary"]), 145)
for (fam in unique(gene$family)) {
  idx <- which(gene$family == fam)
  expected <- p.adjust(ifelse(is.na(gene$p_chip[idx]), 1, gene$p_chip[idx]), "BH")
  add(paste0("BH_replay_", fam), gene$p_bh_family[idx], expected, 1e-14)
}

beta_df <- read.delim(gzfile(file.path(res, "gate16_promoter_gene_beta_matrix.tsv.gz")), check.names = FALSE)
rownames(beta_df) <- beta_df[[1]]; beta <- as.matrix(beta_df[, -1, drop = FALSE]); storage.mode(beta) <- "double"
expr_df <- read.delim(gzfile(file.path(root, "results/gate4/emtab7264_rma_unambiguous_gene_matrix.tsv.gz")), check.names = FALSE)
rownames(expr_df) <- expr_df$gene_symbol
cor_tab <- read.delim(file.path(res, "gate16_methylation_expression_correlations.tsv"))
rho_replay <- vapply(core12, function(g) {
  if (!g %in% rownames(beta) || all(!is.finite(beta[g, ]))) return(NA_real_)
  cor(beta[g, ], as.numeric(expr_df[g, colnames(beta)]), method = "spearman", use = "complete.obs")
}, numeric(1))
rho_obs <- cor_tab$rho[match(core12, cor_tab$gene)]
add("core12_spearman_replay", rho_obs, rho_replay, 1e-12)

conv <- read.delim(file.path(res, "gate16_core12_convergence.tsv"))
supported_replay <- conv$grade_p_bh < 0.05 & conv$expression_p_bh < 0.05 & conv$inverse_direction
add("convergence_rule_replay", conv$supported, supported_replay)
add("convergent_count", sum(conv$supported, na.rm = TRUE), 0)
idh <- read.delim(file.path(res, "gate16_idh_hypermethylation_positive_control.tsv"))
add("IDH_positive_control_status", idh$status, "POSITIVE_CONTROL_PASS")
add("IDH_positive_control_direction", idh$adjusted_delta_beta > 0, TRUE)
rank <- read.delim(file.path(res, "gate16_design_rank_audit.tsv"))
add("primary_design_full_rank", rank$rank[1], rank$columns[1])
add("IDH_design_contract_status", rank$status[3], "NOT_EVALUABLE_RANK_DEFICIENT_CHIP_IDH_GRADE")
cnv <- read.delim(file.path(res, "gate16_cnv_asset_status.tsv"))
add("CNV_contract_status", cnv$core12_gene_level_cnv_status, "NOT_EVALUABLE_BY_CONTRACT")

figure_files <- c("G16_F01_matched_multiomics_heatmap.png", "G16_F01_matched_multiomics_heatmap.pdf",
                  "G16_F02_core12_methylation_expression_scatter.png", "G16_F02_core12_methylation_expression_scatter.pdf",
                  "G16_F03_core12_promoter_grade_boxplots.png", "G16_F03_core12_promoter_grade_boxplots.pdf",
                  "G16_F03B_idh_hypermethylation_positive_control.png", "G16_F03B_idh_hypermethylation_positive_control.pdf")
add("all_figure_files_nonempty", all(file.exists(file.path(fig, figure_files)) & file.info(file.path(fig, figure_files))$size > 1000), TRUE)
fm <- read.delim(file.path(res, "gate16_figure_provenance_manifest.tsv"))
add("figure_provenance_rows", nrow(fm), 8)
pal <- read.delim(file.path(root, "config/gate16_published_palette.tsv"))
add("published_palette_hex_locked", all(grepl("^#[0-9A-F]{6}$", pal$hex)), TRUE)
fps <- read.delim(file.path(res, "gate16_input_fingerprints.tsv"), check.names = FALSE)
ok_fp <- all(file.exists(fps$file)) && all(file.info(fps$file)$size == fps$bytes) &&
  all(vapply(fps$file, digest, character(1), algo = "sha256", file = TRUE) == fps$sha256)
add("input_fingerprints_replay", ok_fp, TRUE)

audit <- do.call(rbind, checks)
write.table(audit, file.path(res, "gate16_independent_replay_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (any(audit$status != "PASS")) {
  print(audit[audit$status != "PASS", ]); stop("Gate16 independent replay failed")
}
cat("PASS", nrow(audit), "of", nrow(audit), "independent checks\n")
