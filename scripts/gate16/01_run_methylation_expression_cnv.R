#!/usr/bin/env Rscript

.libPaths(c(file.path(normalizePath(".", mustWork = TRUE), ".Rlib", "gate16"), .libPaths()))
suppressPackageStartupMessages({
  library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(limma)
  library(readxl)
  library(ggplot2)
  library(patchwork)
  library(digest)
  library(jsonlite)
})

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(160019)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "gate16")
fig_dir <- file.path(root, "figures", "gate16")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

manifest_file <- file.path(root, "config", "gate16_idat_manifest.tsv")
lock_file <- file.path(root, "config", "gate16_multiomics_lock.tsv")
palette_file <- file.path(root, "config", "gate16_published_palette.tsv")
sample_map_file <- file.path(root, "results", "gate4", "emtab7264_four_modal_core_sample_map.tsv")
expr_file <- file.path(root, "results", "gate4", "emtab7264_rma_unambiguous_gene_matrix.tsv.gz")
supp_file <- file.path(root, "data", "reference", "published_source", "Nicolle2019_Supplementary_Data_1.xlsx")
p7_file <- file.path(root, "results", "gate3", "gse184118_cnmf_program_top_genes.tsv")
biostudies_8213 <- file.path(root, "data", "reference", "biostudies", "E-MTAB-8213_api.json")
required <- c(manifest_file, lock_file, palette_file, sample_map_file, expr_file, supp_file, p7_file, biostudies_8213)
stopifnot(all(file.exists(required)))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
p7_tab <- read.delim(p7_file, check.names = FALSE)
p7_top30 <- p7_tab$gene[p7_tab$program == "P7" & p7_tab$rank <= 30]
stopifnot(length(p7_top30) == 30L, length(unique(p7_top30)) == 30L)
all_locked_genes <- union(core12, p7_top30)

pal <- c(g2 = "#EB6F68", g3 = "#00B2B6", charcoal = "#36383A", gray = "#C8C7C7",
         low = "#1F78B4", high = "#E31A1C", idh = "#238B45", cdkn2a = "#80B1D3",
         paper = "#FFFFFF", ink = "#231F20")
save_png <- function(filename, plot_object, width, height) {
  grDevices::png(filename, width = width, height = height, units = "in", res = 300, type = "cairo")
  print(plot_object)
  grDevices::dev.off()
}

# Re-audit local files against the official API sizes at analysis time.
mf <- read.delim(manifest_file, check.names = FALSE)
mf$absolute_path <- file.path(root, mf$destination)
mf$observed_now <- ifelse(file.exists(mf$absolute_path), file.info(mf$absolute_path)$size, 0)
mf$size_match_now <- mf$observed_now == mf$expected_bytes
pair_status <- do.call(rbind, lapply(split(mf, mf$sample_id), function(x) {
  data.frame(sample_id = x$sample_id[1], grade = x$grade[1], n_files = nrow(x),
             n_size_matched = sum(x$size_match_now), pair_eligible = nrow(x) == 2L && all(x$size_match_now),
             observed_bytes = sum(x$observed_now), expected_bytes = sum(x$expected_bytes),
             reason = if (nrow(x) == 2L && all(x$size_match_now)) "COMPLETE_PAIR" else "OFFICIAL_OR_LOCAL_FILE_TRUNCATION")
}))
write.table(pair_status, file.path(res_dir, "gate16_idat_pair_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
eligible_samples <- pair_status$sample_id[pair_status$pair_eligible]
stopifnot(length(eligible_samples) == 55L, identical(sort(setdiff(unique(mf$sample_id), eligible_samples)), "LY019"))

# minfi's IDAT reader is given an ASCII symlink to avoid the system locale's
# inability to pass non-ASCII absolute paths to lower-level readers.
idat_dir <- file.path(root, "data", "raw", "E-MTAB-7263_G2G3")
idat_link <- tempfile(pattern = "gate16_idat_")
stopifnot(file.symlink(idat_dir, idat_link))
on.exit(unlink(idat_link), add = TRUE)
eligible_manifest <- mf[mf$sample_id %in% eligible_samples & mf$size_match_now, , drop = FALSE]
basenames <- tapply(eligible_manifest$file_name, eligible_manifest$sample_id,
                    function(x) unique(sub("_(Red|Grn)\\.idat$", "", x)))
stopifnot(all(lengths(basenames) == 1L))

sample_map <- read.delim(sample_map_file, check.names = FALSE)
meta <- sample_map[match(eligible_samples, sample_map$sample_id), , drop = FALSE]
stopifnot(!anyNA(meta$sample_id), all(meta$grade_binary %in% c("G2", "G3")))
meta$chip <- sub("_.*$", "", unlist(basenames[meta$sample_id]))
meta$Basename <- file.path(idat_link, unlist(basenames[meta$sample_id]))
targets <- data.frame(Sample_Name = meta$sample_id, Basename = meta$Basename,
                      grade = meta$grade_binary, center = meta$center, chip = meta$chip,
                      row.names = meta$sample_id)

rg <- read.metharray.exp(targets = targets, extended = TRUE, force = TRUE)
sampleNames(rg) <- targets$Sample_Name
det_p <- detectionP(rg)
sample_fail_fraction <- colMeans(det_p > 0.01, na.rm = TRUE)
sample_qc <- data.frame(sample_id = colnames(det_p), detection_fail_fraction = sample_fail_fraction,
                        threshold = 0.01, pass = sample_fail_fraction <= 0.01)
write.table(sample_qc, file.path(res_dir, "gate16_sample_detection_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
keep_samples <- sample_qc$sample_id[sample_qc$pass]
stopifnot(length(keep_samples) >= 50L)
rg <- rg[, keep_samples]
det_p <- det_p[, keep_samples, drop = FALSE]
meta <- meta[match(keep_samples, meta$sample_id), , drop = FALSE]

mset <- preprocessIllumina(rg, bg.correct = TRUE, normalize = "controls")
beta_all <- getBeta(mset)
m_all <- getM(mset)
stopifnot(identical(colnames(beta_all), meta$sample_id))

anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno <- as.data.frame(anno)
rownames(anno) <- anno$Name
common_probes <- Reduce(intersect, list(rownames(det_p), rownames(beta_all), rownames(anno)))
det_pass <- rowSums(det_p[common_probes, , drop = FALSE] < 0.01) == ncol(det_p)
ann_common <- anno[common_probes, , drop = FALSE]
autosomal <- !(ann_common$chr %in% c("chrX", "chrY"))
no_cpg_snp <- (is.na(ann_common$CpG_rs) | ann_common$CpG_rs == "")
no_sbe_snp <- (is.na(ann_common$SBE_rs) | ann_common$SBE_rs == "")
probe_keep <- common_probes[det_pass & autosomal & no_cpg_snp & no_sbe_snp]
beta <- beta_all[probe_keep, , drop = FALSE]
mval <- m_all[probe_keep, , drop = FALSE]
ann <- anno[probe_keep, , drop = FALSE]

probe_qc <- data.frame(
  stage = c("raw_annotation_intersection", "pass_detection_all_samples", "autosomal",
            "no_CpG_SNP", "no_SBE_SNP", "final"),
  n_probes = c(length(common_probes), sum(det_pass), sum(det_pass & autosomal),
               sum(det_pass & autosomal & no_cpg_snp),
               sum(det_pass & autosomal & no_cpg_snp & no_sbe_snp), length(probe_keep))
)
write.table(probe_qc, file.path(res_dir, "gate16_probe_qc_flow.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(beta = beta, mval = mval, annotation = ann, meta = meta,
             sample_qc = sample_qc, probe_qc = probe_qc),
        file.path(res_dir, "gate16_preprocessed_filtered_cache.rds"), compress = FALSE)

promoter_group_pattern <- "TSS1500|TSS200|5'UTR|1stExon"
promoter_map <- do.call(rbind, lapply(all_locked_genes, function(gene) {
  gene_match <- grepl(paste0("(^|;)", gene, "(;|$)"), ann$UCSC_RefGene_Name)
  promoter_match <- grepl(promoter_group_pattern, ann$UCSC_RefGene_Group)
  ids <- rownames(ann)[gene_match & promoter_match]
  if (length(ids) == 0L) return(data.frame(probe_id = NA_character_, gene = gene, chr = NA, pos = NA,
                                           refgene_group = NA, relation_to_island = NA))
  data.frame(probe_id = ids, gene = gene, chr = ann[ids, "chr"], pos = ann[ids, "pos"],
             refgene_group = ann[ids, "UCSC_RefGene_Group"],
             relation_to_island = ann[ids, "Relation_to_Island"])
}))
write.table(promoter_map, file.path(res_dir, "gate16_locked_promoter_probe_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

mean_by_gene <- function(matrix_object, gene) {
  ids <- unique(na.omit(promoter_map$probe_id[promoter_map$gene == gene]))
  if (length(ids) == 0L) return(rep(NA_real_, ncol(matrix_object)))
  # A small number of 450K probes can yield +/-Inf M values even after
  # detection filtering.  Gene-level summaries are defined over finite probe
  # values only; beta values are unaffected.  This is a numerical-domain rule,
  # not a result-dependent probe exclusion.
  apply(matrix_object[ids, , drop = FALSE], 2, function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else mean(x)
  })
}
gene_m <- t(vapply(all_locked_genes, function(g) mean_by_gene(mval, g), numeric(ncol(mval))))
gene_beta <- t(vapply(all_locked_genes, function(g) mean_by_gene(beta, g), numeric(ncol(beta))))
rownames(gene_m) <- rownames(gene_beta) <- all_locked_genes
colnames(gene_m) <- colnames(gene_beta) <- colnames(beta)
write.table(gene_beta, gzfile(file.path(res_dir, "gate16_promoter_gene_beta_matrix.tsv.gz")),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(gene_m, gzfile(file.path(res_dir, "gate16_promoter_gene_m_matrix.tsv.gz")),
            sep = "\t", quote = FALSE, col.names = NA)

# Add authoritative mutations and CNV from the paper source table.
tmp_xlsx <- tempfile(fileext = ".xlsx")
stopifnot(file.copy(supp_file, tmp_xlsx, overwrite = TRUE))
clinical <- as.data.frame(read_excel(tmp_xlsx, sheet = "MOMsamples"))
unlink(tmp_xlsx)
clinical <- clinical[match(meta$sample_id, clinical$sampleID), , drop = FALSE]
meta$IDH_status <- ifelse(
  is.na(clinical$IDH1.AAmut) & is.na(clinical$IDH2.AAmut), NA_character_,
  ifelse((!is.na(clinical$IDH1.AAmut) & clinical$IDH1.AAmut != "wt") |
           (!is.na(clinical$IDH2.AAmut) & clinical$IDH2.AAmut != "wt"), "mut", "wt")
)
meta$CDKN2A_status <- ifelse(is.na(clinical$CDKN2A.CN), NA_character_,
                             ifelse(clinical$CDKN2A.CN < 0, "loss", "nonloss"))
meta$grade_factor <- factor(meta$grade_binary, levels = c("G2", "G3"))
meta$chip <- factor(meta$chip)
meta$center <- factor(meta$center)

design_chip <- model.matrix(~ chip + grade_factor, data = meta)
design_center <- model.matrix(~ center + grade_factor, data = meta)
stopifnot(qr(design_chip)$rank == ncol(design_chip), qr(design_center)$rank == ncol(design_center))
grade_coef_chip <- "grade_factorG3"
grade_coef_center <- "grade_factorG3"

fit_matrix <- function(mat, design, coef_name) {
  eval <- rowSums(is.finite(mat)) == ncol(mat)
  out <- data.frame(gene = rownames(mat), logFC_M = NA_real_, average_M = NA_real_, t = NA_real_, p = NA_real_)
  if (any(eval)) {
    fit <- eBayes(lmFit(mat[eval, , drop = FALSE], design), robust = TRUE)
    tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    out$logFC_M[match(rownames(tt), out$gene)] <- tt$logFC
    out$average_M[match(rownames(tt), out$gene)] <- tt$AveExpr
    out$t[match(rownames(tt), out$gene)] <- tt$t
    out$p[match(rownames(tt), out$gene)] <- tt$P.Value
  }
  out
}

gene_primary <- fit_matrix(gene_m, design_chip, grade_coef_chip)
gene_center <- fit_matrix(gene_m, design_center, grade_coef_center)
idh_complete <- !is.na(meta$IDH_status)
design_idh <- model.matrix(~ chip + factor(IDH_status, levels = c("wt", "mut")) + grade_factor,
                           data = meta[idh_complete, , drop = FALSE])
idh_design_evaluable <- qr(design_idh)$rank == ncol(design_idh)
if (idh_design_evaluable) {
  gene_idh <- fit_matrix(gene_m[, idh_complete, drop = FALSE], design_idh, grade_coef_chip)
  idh_sensitivity_status <- "EVALUABLE"
} else {
  gene_idh <- data.frame(gene = rownames(gene_m), logFC_M = NA_real_, average_M = NA_real_,
                         t = NA_real_, p = NA_real_)
  idh_sensitivity_status <- "NOT_EVALUABLE_RANK_DEFICIENT_CHIP_IDH_GRADE"
}
design_audit <- data.frame(
  model = c("chip_plus_grade_primary", "center_plus_grade_sensitivity", "chip_plus_IDH_plus_grade_sensitivity"),
  n = c(nrow(design_chip), nrow(design_center), nrow(design_idh)),
  columns = c(ncol(design_chip), ncol(design_center), ncol(design_idh)),
  rank = c(qr(design_chip)$rank, qr(design_center)$rank, qr(design_idh)$rank),
  status = c("EVALUABLE", "EVALUABLE", idh_sensitivity_status)
)
write.table(design_audit, file.path(res_dir, "gate16_design_rank_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gene_results <- merge(gene_primary, gene_center[, c("gene", "logFC_M", "p")], by = "gene", suffixes = c("_chip", "_center"), all = TRUE)
names(gene_results)[names(gene_results) == "logFC_M"] <- "logFC_M_chip"
names(gene_results)[names(gene_results) == "p"] <- "p_chip"
names(gene_results)[names(gene_results) == "logFC_M_center"] <- "logFC_M_center"
names(gene_results)[names(gene_results) == "p_center"] <- "p_center"
gene_results <- merge(gene_results, gene_idh[, c("gene", "logFC_M", "p")], by = "gene", all = TRUE)
names(gene_results)[names(gene_results) == "logFC_M"] <- "logFC_M_chip_idh"
names(gene_results)[names(gene_results) == "p"] <- "p_chip_idh"
gene_results$mean_beta_G2 <- rowMeans(gene_beta[gene_results$gene, meta$grade_binary == "G2", drop = FALSE], na.rm = TRUE)
gene_results$mean_beta_G3 <- rowMeans(gene_beta[gene_results$gene, meta$grade_binary == "G3", drop = FALSE], na.rm = TRUE)
gene_results$delta_beta_G3_minus_G2 <- gene_results$mean_beta_G3 - gene_results$mean_beta_G2
gene_results$n_promoter_probes <- vapply(gene_results$gene, function(g) sum(!is.na(promoter_map$probe_id[promoter_map$gene == g])), integer(1))
gene_results$family <- ifelse(gene_results$gene %in% core12, "core12_primary", "p7_top30_secondary")
gene_results$p_bh_family <- NA_real_
for (fam in unique(gene_results$family)) {
  idx <- which(gene_results$family == fam)
  gene_results$p_bh_family[idx] <- p.adjust(ifelse(is.na(gene_results$p_chip[idx]), 1, gene_results$p_chip[idx]), method = "BH")
}
gene_results$p_center_bh_family <- NA_real_
gene_results$p_chip_idh_bh_family <- NA_real_
for (fam in unique(gene_results$family)) {
  idx <- which(gene_results$family == fam)
  gene_results$p_center_bh_family[idx] <- p.adjust(ifelse(is.na(gene_results$p_center[idx]), 1, gene_results$p_center[idx]), method = "BH")
  gene_results$p_chip_idh_bh_family[idx] <- p.adjust(ifelse(is.na(gene_results$p_chip_idh[idx]), 1, gene_results$p_chip_idh[idx]), method = "BH")
}
gene_results <- gene_results[match(all_locked_genes, gene_results$gene), ]
write.table(gene_results, file.path(res_dir, "gate16_promoter_gene_grade_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Core12 probe-level secondary analysis.
core_probe_map <- unique(promoter_map[promoter_map$gene %in% core12 & !is.na(promoter_map$probe_id), c("probe_id", "gene", "chr", "pos", "refgene_group", "relation_to_island")])
core_probe_ids <- unique(core_probe_map$probe_id)
probe_fit <- eBayes(lmFit(mval[core_probe_ids, , drop = FALSE], design_chip), robust = TRUE)
probe_tt <- topTable(probe_fit, coef = grade_coef_chip, number = Inf, sort.by = "none")
probe_results <- data.frame(probe_id = rownames(probe_tt), logFC_M = probe_tt$logFC,
                            average_M = probe_tt$AveExpr, t = probe_tt$t, p = probe_tt$P.Value,
                            p_bh = p.adjust(probe_tt$P.Value, method = "BH"))
probe_results$mean_beta_G2 <- rowMeans(beta[probe_results$probe_id, meta$grade_binary == "G2", drop = FALSE])
probe_results$mean_beta_G3 <- rowMeans(beta[probe_results$probe_id, meta$grade_binary == "G3", drop = FALSE])
probe_results$delta_beta_G3_minus_G2 <- probe_results$mean_beta_G3 - probe_results$mean_beta_G2
probe_results <- merge(probe_results, core_probe_map, by = "probe_id", all.x = TRUE)
write.table(probe_results, file.path(res_dir, "gate16_core12_promoter_cpg_grade_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Matched methylation-expression correlations.
expr <- read.delim(gzfile(expr_file), check.names = FALSE)
rownames(expr) <- expr$gene_symbol
expr_mat <- as.matrix(expr[all_locked_genes, meta$sample_id, drop = FALSE])
storage.mode(expr_mat) <- "double"
cor_rows <- lapply(all_locked_genes, function(g) {
  bx <- as.numeric(gene_beta[g, meta$sample_id])
  ex <- as.numeric(expr_mat[g, meta$sample_id])
  ok <- is.finite(bx) & is.finite(ex)
  if (sum(ok) < 10L) return(data.frame(gene = g, n = sum(ok), rho = NA, p = NA, residual_rho = NA, residual_p = NA))
  ct <- suppressWarnings(cor.test(bx[ok], ex[ok], method = "spearman", exact = FALSE))
  mb_res <- residuals(lm(bx[ok] ~ droplevels(meta$chip[ok])))
  ex_res <- residuals(lm(ex[ok] ~ droplevels(meta$center[ok])))
  rt <- suppressWarnings(cor.test(mb_res, ex_res, method = "spearman", exact = FALSE))
  data.frame(gene = g, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value,
             residual_rho = unname(rt$estimate), residual_p = rt$p.value)
})
cor_results <- do.call(rbind, cor_rows)
cor_results$family <- ifelse(cor_results$gene %in% core12, "core12_primary", "p7_top30_secondary")
cor_results$p_bh_family <- NA_real_
cor_results$residual_p_bh_family <- NA_real_
for (fam in unique(cor_results$family)) {
  idx <- which(cor_results$family == fam)
  cor_results$p_bh_family[idx] <- p.adjust(ifelse(is.na(cor_results$p[idx]), 1, cor_results$p[idx]), method = "BH")
  cor_results$residual_p_bh_family[idx] <- p.adjust(ifelse(is.na(cor_results$residual_p[idx]), 1, cor_results$residual_p[idx]), method = "BH")
}
write.table(cor_results, file.path(res_dir, "gate16_methylation_expression_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# IDH hypermethylation positive control.
island_ids <- rownames(ann)[ann$Relation_to_Island == "Island"]
global_island_beta <- apply(beta[island_ids, , drop = FALSE], 2, median, na.rm = TRUE)
idh_df <- data.frame(value = global_island_beta, chip = meta$chip, IDH = factor(meta$IDH_status, levels = c("wt", "mut")))
idh_df <- idh_df[complete.cases(idh_df), , drop = FALSE]
idh_fit <- summary(lm(value ~ chip + IDH, data = idh_df))
idh_row <- idh_fit$coefficients["IDHmut", ]
idh_control <- data.frame(n = nrow(idh_df), wt_n = sum(idh_df$IDH == "wt"), mut_n = sum(idh_df$IDH == "mut"),
                          mean_beta_wt = mean(idh_df$value[idh_df$IDH == "wt"]),
                          mean_beta_mut = mean(idh_df$value[idh_df$IDH == "mut"]),
                          adjusted_delta_beta = idh_row["Estimate"], se = idh_row["Std. Error"],
                          t = idh_row["t value"], p = idh_row["Pr(>|t|)"],
                          status = ifelse(idh_row["Estimate"] > 0 && idh_row["Pr(>|t|)"] < 0.05,
                                          "POSITIVE_CONTROL_PASS", "POSITIVE_CONTROL_FAIL"))
write.table(data.frame(sample_id = meta$sample_id, grade = meta$grade_binary, chip = meta$chip,
                       IDH_status = meta$IDH_status, global_island_beta = global_island_beta),
            file.path(res_dir, "gate16_global_island_beta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(idh_control, file.path(res_dir, "gate16_idh_hypermethylation_positive_control.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Available CDKN2A-only CNV feature and explicit gene-level CNV non-evaluability.
g23_all <- sample_map[sample_map$grade_binary %in% c("G2", "G3"), , drop = FALSE]
expr_core_all <- as.matrix(expr[core12, g23_all$sample_id, drop = FALSE])
score_all <- colMeans(t(scale(t(expr_core_all))))
meta$core12_expression_score <- score_all[match(meta$sample_id, names(score_all))]
cdk_df <- data.frame(score = meta$core12_expression_score, center = meta$center,
                     loss = factor(meta$CDKN2A_status, levels = c("nonloss", "loss")))
cdk_df <- cdk_df[complete.cases(cdk_df), , drop = FALSE]
cdk_fit <- summary(lm(score ~ center + loss, data = cdk_df))
cdk_row <- cdk_fit$coefficients["lossloss", ]
cdkn2a_result <- data.frame(n = nrow(cdk_df), loss_n = sum(cdk_df$loss == "loss"), nonloss_n = sum(cdk_df$loss == "nonloss"),
                            adjusted_score_difference = cdk_row["Estimate"], se = cdk_row["Std. Error"],
                            t = cdk_row["t value"], p = cdk_row["Pr(>|t|)"],
                            interpretation = "descriptive CDKN2A-only feature; not core12 gene-level CNV")
write.table(cdkn2a_result, file.path(res_dir, "gate16_cdkn2a_loss_core12_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cnv_asset <- data.frame(
  accession = "E-MTAB-8213", official_file_count = 2,
  named_raw_pointer = "CART_SNP_FinalReport_NE.txt",
  pointer_present_in_official_files = FALSE,
  processed_segment_or_gene_matrix_present = FALSE,
  core12_gene_level_cnv_status = "NOT_EVALUABLE_BY_CONTRACT",
  reason = "BioStudies exposes only IDF and SDRF; named SNP final report is absent"
)
write.table(cnv_asset, file.path(res_dir, "gate16_cnv_asset_status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Convergence table follows the frozen, multi-layer rule.
core_grade <- gene_results[match(core12, gene_results$gene), ]
core_cor <- cor_results[match(core12, cor_results$gene), ]
convergence <- data.frame(
  gene = core12, n_promoter_probes = core_grade$n_promoter_probes,
  delta_beta_G3_minus_G2 = core_grade$delta_beta_G3_minus_G2,
  grade_logFC_M = core_grade$logFC_M_chip, grade_p_bh = core_grade$p_bh_family,
  expression_rho = core_cor$rho, expression_p_bh = core_cor$p_bh_family,
  inverse_direction = core_cor$rho < 0
)
convergence$supported <- convergence$grade_p_bh < 0.05 & convergence$expression_p_bh < 0.05 & convergence$inverse_direction
convergence$status <- ifelse(convergence$supported, "SUPPORTED_METHYLATION_EXPRESSION_CONVERGENCE", "NOT_SUPPORTED")
write.table(convergence, file.path(res_dir, "gate16_core12_convergence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# G16_F01: Nicolle 2019 Fig.4b multiomics annotation/heatmap grammar.
sample_order <- meta$sample_id[order(meta$core12_expression_score)]
expr_core <- expr_mat[core12, sample_order, drop = FALSE]
expr_z <- t(scale(t(expr_core)))
meth_core <- gene_beta[core12, sample_order, drop = FALSE]
meth_z <- t(scale(t(meth_core)))
heat_source <- rbind(
  data.frame(modality = "Expression", gene = rep(core12, each = length(sample_order)),
             sample_id = rep(sample_order, times = length(core12)), z = as.vector(t(expr_z))),
  data.frame(modality = "Promoter methylation", gene = rep(core12, each = length(sample_order)),
             sample_id = rep(sample_order, times = length(core12)), z = as.vector(t(meth_z)))
)
heat_source$row_label <- paste(heat_source$modality, heat_source$gene, sep = " | ")
heat_source$sample_order <- match(heat_source$sample_id, sample_order)
heat_source$row_label <- factor(heat_source$row_label,
                                levels = rev(c(paste("Expression", core12, sep = " | "),
                                               paste("Promoter methylation", core12, sep = " | "))))
write.table(heat_source, file.path(res_dir, "gate16_multiomics_heatmap_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

annotation_source <- data.frame(sample_id = sample_order, sample_order = seq_along(sample_order),
                                grade = meta$grade_binary[match(sample_order, meta$sample_id)],
                                IDH = meta$IDH_status[match(sample_order, meta$sample_id)],
                                CDKN2A = meta$CDKN2A_status[match(sample_order, meta$sample_id)])
ann_long <- rbind(
  data.frame(sample_order = annotation_source$sample_order, feature = "Grade",
             fill = ifelse(annotation_source$grade == "G3", pal["g3"], pal["g2"])),
  data.frame(sample_order = annotation_source$sample_order, feature = "IDH",
             fill = ifelse(is.na(annotation_source$IDH), pal["gray"], ifelse(annotation_source$IDH == "mut", pal["idh"], pal["paper"]))),
  data.frame(sample_order = annotation_source$sample_order, feature = "CDKN2A loss",
             fill = ifelse(is.na(annotation_source$CDKN2A), pal["gray"], ifelse(annotation_source$CDKN2A == "loss", pal["cdkn2a"], pal["paper"])))
)
ann_long$feature <- factor(ann_long$feature, levels = rev(c("Grade", "IDH", "CDKN2A loss")))
write.table(ann_long, file.path(res_dir, "gate16_multiomics_annotation_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_ann <- ggplot(ann_long, aes(sample_order, feature, fill = fill)) +
  geom_tile(color = "#D6D5D5", linewidth = 0.12) + scale_fill_identity() +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 8) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), plot.margin = margin(2, 4, 0, 4))
p_heat <- ggplot(heat_source, aes(sample_order, row_label, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = pal["low"], mid = pal["paper"], high = pal["high"], midpoint = 0,
                       limits = c(-2.5, 2.5), oob = scales::squish, name = "row z") +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  labs(x = "Matched G2/G3 tumors ordered by core12 expression score", y = NULL) +
  theme_classic(base_size = 7) + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                                      plot.margin = margin(0, 4, 2, 4))
g_heat <- p_ann / p_heat + plot_layout(heights = c(1.2, 8))
save_png(file.path(fig_dir, "G16_F01_matched_multiomics_heatmap.png"), g_heat, 9.2, 7.5)
ggsave(file.path(fig_dir, "G16_F01_matched_multiomics_heatmap.pdf"), g_heat, width = 9.2, height = 7.5, device = cairo_pdf, bg = "white")

# G16_F02: published methylation-expression scatter grammar; all 12 genes shown.
scatter_source <- do.call(rbind, lapply(core12, function(g) {
  data.frame(gene = g, sample_id = meta$sample_id, promoter_beta = gene_beta[g, meta$sample_id],
             expression = expr_mat[g, meta$sample_id], grade = meta$grade_binary)
}))
scatter_source <- merge(scatter_source, cor_results[, c("gene", "rho", "p_bh_family")], by = "gene", all.x = TRUE)
scatter_source$facet <- with(scatter_source, paste0(gene, "\nrho=", sprintf("%.2f", rho),
                                                    ", BH=", formatC(p_bh_family, format = "g", digits = 2)))
write.table(scatter_source, file.path(res_dir, "gate16_methylation_expression_scatter_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_scatter <- ggplot(scatter_source, aes(promoter_beta, expression)) +
  geom_point(aes(fill = grade), shape = 21, color = pal["charcoal"], size = 1.5, stroke = 0.3, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = pal["charcoal"], fill = pal["gray"], linewidth = 0.55) +
  scale_fill_manual(values = c(G2 = unname(pal["g2"]), G3 = unname(pal["g3"]))) +
  facet_wrap(~ facet, scales = "free", ncol = 4) +
  labs(x = "Mean promoter beta", y = "mRNA expression", fill = NULL) +
  theme_classic(base_size = 8) + theme(strip.background = element_blank(), legend.position = "top")
save_png(file.path(fig_dir, "G16_F02_core12_methylation_expression_scatter.png"), p_scatter, 10.0, 7.2)
ggsave(file.path(fig_dir, "G16_F02_core12_methylation_expression_scatter.pdf"), p_scatter, width = 10.0, height = 7.2, device = cairo_pdf, bg = "white")

# G16_F03: exact Shimada 2022 Fig.2 boxplot grammar for all frozen core genes.
box_source <- do.call(rbind, lapply(core12, function(g) {
  gr <- gene_results[gene_results$gene == g, ]
  data.frame(gene = g, sample_id = meta$sample_id, grade = meta$grade_binary,
             promoter_beta = gene_beta[g, meta$sample_id], p_bh = gr$p_bh_family)
}))
box_source$facet <- with(box_source, paste0(gene, "\nBH=", formatC(p_bh, format = "g", digits = 2)))
write.table(box_source, file.path(res_dir, "gate16_core12_promoter_boxplot_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_box <- ggplot(box_source, aes(grade, promoter_beta, fill = grade)) +
  geom_boxplot(width = 0.58, color = pal["charcoal"], linewidth = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, shape = 21, color = pal["charcoal"], size = 1.3, stroke = 0.25, alpha = 0.8) +
  scale_fill_manual(values = c(G2 = unname(pal["g2"]), G3 = unname(pal["g3"])), guide = "none") +
  facet_wrap(~ facet, scales = "free_y", ncol = 4) +
  labs(x = NULL, y = "Mean promoter beta") +
  theme_classic(base_size = 8) + theme(strip.background = element_blank())
save_png(file.path(fig_dir, "G16_F03_core12_promoter_grade_boxplots.png"), p_box, 9.2, 7.0)
ggsave(file.path(fig_dir, "G16_F03_core12_promoter_grade_boxplots.pdf"), p_box, width = 9.2, height = 7.0, device = cairo_pdf, bg = "white")

# G16_F03B: original-study positive control, same published boxplot grammar.
idh_plot_source <- data.frame(sample_id = rownames(idh_df), IDH = idh_df$IDH, global_island_beta = idh_df$value)
write.table(idh_plot_source, file.path(res_dir, "gate16_idh_boxplot_source.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_idh <- ggplot(idh_plot_source, aes(IDH, global_island_beta, fill = IDH)) +
  geom_boxplot(width = 0.58, color = pal["charcoal"], linewidth = 0.65, outlier.shape = NA) +
  geom_jitter(width = 0.1, shape = 21, color = pal["charcoal"], size = 1.7, stroke = 0.25) +
  scale_fill_manual(values = c(wt = unname(pal["g2"]), mut = unname(pal["g3"])), guide = "none") +
  annotate("text", x = 1.5, y = max(idh_plot_source$global_island_beta),
           label = paste0("chip-adjusted p=", format.pval(idh_control$p, digits = 3, eps = 0.001)), vjust = -0.4) +
  labs(x = NULL, y = "Median CpG-island beta") + theme_classic(base_size = 10)
save_png(file.path(fig_dir, "G16_F03B_idh_hypermethylation_positive_control.png"), p_idh, 4.2, 4.0)
ggsave(file.path(fig_dir, "G16_F03B_idh_hypermethylation_positive_control.pdf"), p_idh, width = 4.2, height = 4.0, device = cairo_pdf, bg = "white")

n_convergent <- sum(convergence$supported, na.rm = TRUE)
n_grade_core <- sum(convergence$grade_p_bh < 0.05, na.rm = TRUE)
n_corr_core <- sum(convergence$expression_p_bh < 0.05, na.rm = TRUE)
status <- if (n_convergent > 0L) paste0("COMPLETE_CORE_CONVERGENCE_", n_convergent) else "COMPLETE_NO_CORE_METHYLATION_EXPRESSION_CONVERGENCE"
summary_tab <- data.frame(
  item = c("gate_status", "frozen_g23_samples", "repository_truncated_pairs", "idat_pairs_loaded",
           "sample_qc_pass", "final_probes", "core12_promoter_cpgs", "core12_grade_bh_lt_0.05",
           "core12_expression_correlation_bh_lt_0.05", "core12_convergent_genes",
           "idh_positive_control", "cnv_core12_status"),
  value = c(status, 56, 1, length(eligible_samples), length(keep_samples), length(probe_keep),
            length(core_probe_ids), n_grade_core, n_corr_core, n_convergent,
            idh_control$status, cnv_asset$core12_gene_level_cnv_status)
)
write.table(summary_tab, file.path(res_dir, "gate16_gate_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(status, file.path(res_dir, "gate16_status.txt"))

# Fingerprints include every eligible IDAT and the observed truncated official object.
fingerprint_files <- c(required, mf$absolute_path[file.exists(mf$absolute_path)])
fingerprints <- data.frame(file = fingerprint_files, bytes = file.info(fingerprint_files)$size,
                           sha256 = vapply(fingerprint_files, digest, character(1), algo = "sha256", file = TRUE))
write.table(fingerprints, file.path(res_dir, "gate16_input_fingerprints.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
environment <- list(
  timestamp = format(Sys.time(), tz = "UTC", usetz = TRUE), R = R.version.string, platform = R.version$platform,
  packages = as.list(vapply(c("minfi", "IlluminaHumanMethylation450kmanifest",
                              "IlluminaHumanMethylation450kanno.ilmn12.hg19", "limma", "ggplot2", "patchwork"),
                            function(x) as.character(packageVersion(x)), character(1))),
  seed = 160019L
)
write_json(environment, file.path(res_dir, "gate16_environment.json"), pretty = TRUE, auto_unbox = TRUE)

figure_manifest <- data.frame(
  figure_id = c("G16_F01", "G16_F01", "G16_F02", "G16_F02", "G16_F03", "G16_F03", "G16_F03B", "G16_F03B"),
  file = c("G16_F01_matched_multiomics_heatmap.png", "G16_F01_matched_multiomics_heatmap.pdf",
           "G16_F02_core12_methylation_expression_scatter.png", "G16_F02_core12_methylation_expression_scatter.pdf",
           "G16_F03_core12_promoter_grade_boxplots.png", "G16_F03_core12_promoter_grade_boxplots.pdf",
           "G16_F03B_idh_hypermethylation_positive_control.png", "G16_F03B_idh_hypermethylation_positive_control.pdf"),
  plot_type = c(rep("matched multiomics annotated heatmap", 2), rep("methylation-expression scatter", 2),
                rep("grouped promoter methylation boxplots", 4)),
  published_source = c(rep("Nicolle et al. Nature Communications 2019", 2),
                       rep("Shimada et al. British Journal of Cancer 2022", 2),
                       rep("Shimada et al. British Journal of Cancer 2022", 4)),
  source_panel = c(rep("Fig.4b", 2), rep("Fig.1-2 methylation-expression panels", 2), rep("Fig.2a-b", 4)),
  palette_file = "config/gate16_published_palette.tsv",
  source_table = c(rep("results/gate16/gate16_multiomics_heatmap_source.tsv", 2),
                   rep("results/gate16/gate16_methylation_expression_scatter_source.tsv", 2),
                   rep("results/gate16/gate16_core12_promoter_boxplot_source.tsv", 2),
                   rep("results/gate16/gate16_idh_boxplot_source.tsv", 2)),
  status = "GENERATED_BY_LOCKED_CONTRACT"
)
write.table(figure_manifest, file.path(res_dir, "gate16_figure_provenance_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(status, "\n")
cat("Loaded IDAT pairs:", length(eligible_samples), "; sample QC pass:", length(keep_samples), "\n")
cat("Final probes:", length(probe_keep), "; core promoter probes:", length(core_probe_ids), "\n")
cat("Core grade methylation BH<0.05:", n_grade_core, "; cross-omic correlation BH<0.05:", n_corr_core,
    "; convergent:", n_convergent, "\n")
cat("IDH positive control:", idh_control$status, "P", idh_control$p, "\n")
