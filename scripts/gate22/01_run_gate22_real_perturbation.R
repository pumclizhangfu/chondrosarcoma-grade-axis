#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(fgsea)
  library(ggplot2)
  library(digest)
  library(jsonlite)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(220261434)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results/gate22")
fig_dir <- file.path(root, "figures/gate22")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

status_file <- file.path(res_dir, "gate22_asset_status.txt")
stopifnot(file.exists(status_file), trimws(readLines(status_file)[1]) == "PASS_ASSET_READY_FOR_FROZEN_ANALYSIS")
inputs <- c(
  "config/gate22_perturbation_lock.tsv", "config/gate22_sample_lock.tsv",
  "config/gate22_figure_contract.tsv", "config/gate22_preregistration_fingerprints.tsv",
  "reports/64_gate22_disease_matched_perturbation_preregistration.md",
  "results/gate13/gate13_frozen_disease_query.tsv",
  "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt",
  "results/gate10/gate10_primary_direction_summary.tsv",
  "results/gate22/gate22_GSE156565_processed_gene_matrix.tsv.gz",
  "results/gate22/gate22_GSE248490_raw_gene_counts.tsv.gz",
  "results/gate22/gate22_GSE289237_raw_gene_counts.tsv.gz",
  "results/gate22/gate22_GSE261434_raw_gene_counts.tsv.gz"
)
stopifnot(all(file.exists(file.path(root, inputs))))

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
sample_lock <- read.delim(file.path(root, "config/gate22_sample_lock.tsv"), check.names = FALSE)
query <- read.delim(file.path(root, "results/gate13/gate13_frozen_disease_query.tsv"), check.names = FALSE)
pathways <- split(query$gene_symbol, query$query_arm)
stopifnot(length(pathways$G3_up) == 150L, length(pathways$G3_down) == 26L)
gmt_lines <- strsplit(readLines(file.path(root, "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt"), warn = FALSE), "\t", fixed = TRUE)
hallmark <- setNames(lapply(gmt_lines, function(x) x[-c(1, 2)]), vapply(gmt_lines, `[`, character(1), 1))

read_matrix <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  rownames(x) <- x[[1]]
  m <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  stopifnot(!anyDuplicated(rownames(m)), !anyNA(m), all(is.finite(m)))
  m
}

fit_processed <- function(expr, conditions, contrast_strings, contrast_ids) {
  condition <- factor(conditions, levels = unique(conditions))
  design <- model.matrix(~0 + condition)
  colnames(design) <- levels(condition)
  cm <- makeContrasts(contrasts = contrast_strings, levels = design)
  fit <- eBayes(contrasts.fit(lmFit(expr, design), cm))
  list(expr = expr, fit = fit, contrast_ids = contrast_ids)
}

fit_counts <- function(counts, conditions, contrast_strings, contrast_ids) {
  condition <- factor(conditions, levels = unique(conditions))
  design <- model.matrix(~0 + condition)
  colnames(design) <- levels(condition)
  keep <- rowSums(cpm(counts) >= 1) >= 3
  dge <- DGEList(counts = round(counts[keep, , drop = FALSE]))
  dge <- calcNormFactors(dge, method = "TMM")
  v <- voom(dge, design, plot = FALSE)
  cm <- makeContrasts(contrasts = contrast_strings, levels = design)
  fit <- eBayes(contrasts.fit(lmFit(v, design), cm))
  list(expr = v$E, fit = fit, contrast_ids = contrast_ids, retained = sum(keep), total = length(keep))
}

extract_de <- function(obj) {
  do.call(rbind, lapply(seq_along(obj$contrast_ids), function(j) {
    tt <- topTable(obj$fit, coef = j, number = Inf, sort.by = "none")
    data.frame(contrast_id = obj$contrast_ids[j], gene_symbol = rownames(tt),
               logFC = tt$logFC, AveExpr = tt$AveExpr, moderated_t = tt$t,
               p_value = tt$P.Value, BH = tt$adj.P.Val, stringsAsFactors = FALSE)
  }))
}

meta156 <- sample_lock[sample_lock$dataset == "GSE156565", ]
m156 <- read_matrix(file.path(res_dir, "gate22_GSE156565_processed_gene_matrix.tsv.gz"))
o156 <- fit_processed(m156[, meta156$sample_id], meta156$condition,
                      c("siHIF1A-siNC", "siEPAS1-siNC"),
                      c("GSE156565_HIF1A", "GSE156565_EPAS1"))

meta248 <- sample_lock[sample_lock$dataset == "GSE248490", ]
m248 <- read_matrix(file.path(res_dir, "gate22_GSE248490_raw_gene_counts.tsv.gz"))
o248 <- fit_counts(m248[, meta248$sample_id], meta248$condition, "shSIRT1-shFirefly", "GSE248490_SIRT1")

meta289 <- sample_lock[sample_lock$dataset == "GSE289237", ]
m289 <- read_matrix(file.path(res_dir, "gate22_GSE289237_raw_gene_counts.tsv.gz"))
o289 <- fit_counts(m289[, meta289$sample_id], meta289$condition, "HMGA2_OE-scrambled_control", "GSE289237_HMGA2")

meta261 <- sample_lock[sample_lock$dataset == "GSE261434", ]
m261 <- read_matrix(file.path(res_dir, "gate22_GSE261434_raw_gene_counts.tsv.gz"))
group261 <- factor(paste(meta261$cell_line, meta261$condition, sep = "_"),
                   levels = c("L2975_DMSO", "L2975_enasidenib", "SW1353_DMSO", "SW1353_enasidenib"))
design261 <- model.matrix(~0 + group261)
colnames(design261) <- levels(group261)
keep261 <- rowSums(cpm(m261) >= 1) >= 3
dge261 <- calcNormFactors(DGEList(counts = round(m261[keep261, meta261$sample_id])), method = "TMM")
v261 <- voom(dge261, design261, plot = FALSE)
cm261 <- makeContrasts(
  L2975 = L2975_enasidenib - L2975_DMSO,
  SW1353 = SW1353_enasidenib - SW1353_DMSO,
  pooled = ((L2975_enasidenib - L2975_DMSO) + (SW1353_enasidenib - SW1353_DMSO)) / 2,
  interaction = (SW1353_enasidenib - SW1353_DMSO) - (L2975_enasidenib - L2975_DMSO),
  levels = design261
)
fit261 <- eBayes(contrasts.fit(lmFit(v261, design261), cm261))
o261 <- list(expr = v261$E, fit = fit261,
             contrast_ids = c("GSE261434_L2975", "GSE261434_SW1353", "GSE261434_pooled", "GSE261434_interaction"),
             retained = sum(keep261), total = length(keep261))

de <- rbind(extract_de(o156), extract_de(o248), extract_de(o289), extract_de(o261))
de_con <- gzfile(file.path(res_dir, "gate22_all_contrast_limma.tsv.gz"), "wt")
write.table(de, de_con, sep = "\t", quote = FALSE, row.names = FALSE)
close(de_con)
write.table(data.frame(dataset = c("GSE156565", "GSE248490", "GSE289237", "GSE261434"),
                       input_rows = c(nrow(m156), nrow(m248), nrow(m289), nrow(m261)),
                       modeled_rows = c(nrow(o156$expr), nrow(o248$expr), nrow(o289$expr), nrow(o261$expr)),
                       preprocessing = c("official processed matrix + locked GPL16686 HGNC map", rep("raw counts + CPM filter + TMM + voom", 3))),
            file.path(res_dir, "gate22_preprocessing_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

expr_by_dataset <- list(GSE156565 = o156$expr, GSE248490 = o248$expr, GSE289237 = o289$expr, GSE261434 = o261$expr)
for (ds in names(expr_by_dataset)) {
  con <- gzfile(file.path(res_dir, paste0("gate22_", ds, "_normalized_log_expression.tsv.gz")), "wt")
  write.table(data.frame(gene_symbol=rownames(expr_by_dataset[[ds]]), expr_by_dataset[[ds]], check.names=FALSE),
              con, sep="\t", quote=FALSE, row.names=FALSE)
  close(con)
}
replicate_rows <- list()
for (ds in names(expr_by_dataset)) {
  md <- sample_lock[sample_lock$dataset == ds, ]
  md$qc_group <- if (ds == "GSE261434") paste(md$cell_line, md$condition, sep = "_") else md$condition
  for (grp in unique(md$qc_group)) {
    ids <- md$sample_id[md$qc_group == grp]
    cr <- cor(expr_by_dataset[[ds]][, ids, drop = FALSE], method = "pearson")
    replicate_rows[[length(replicate_rows) + 1L]] <- data.frame(
      dataset = ds, group = grp, n = length(ids), min_pairwise_pearson = min(cr[lower.tri(cr)]),
      qc_pass = min(cr[lower.tri(cr)]) >= 0.90)
  }
}
replicate_qc <- do.call(rbind, replicate_rows)
write.table(replicate_qc, file.path(res_dir, "gate22_replicate_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

primary_ids <- c("GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1", "GSE289237_HMGA2",
                 "GSE261434_L2975", "GSE261434_SW1353", "GSE261434_pooled")
expected_type <- setNames(c("reversal", "reversal", "reversal", "concordance", "reversal", "reversal", "reversal"), primary_ids)
enrich_rows <- list()
for (cid in primary_ids) {
  dd <- de[de$contrast_id == cid, ]
  ranks <- setNames(dd$moderated_t, dd$gene_symbol)
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  coverage <- vapply(pathways, function(gs) sum(gs %in% names(ranks)), integer(1))
  eligible <- coverage >= c(G3_down = ceiling(0.8 * length(pathways$G3_down)), G3_up = ceiling(0.8 * length(pathways$G3_up)))
  fg <- fgseaMultilevel(pathways = pathways[eligible], stats = ranks, minSize = 20, maxSize = 500, eps = 0)
  for (arm in names(pathways)) {
    row <- fg[fg$pathway == arm, ]
    enrich_rows[[length(enrich_rows) + 1L]] <- data.frame(
      contrast_id = cid, expected_type = expected_type[cid], query_arm = arm,
      frozen_n = length(pathways[[arm]]), measured_n = coverage[arm], coverage_pass = eligible[arm],
      NES = if (nrow(row)) row$NES else NA_real_, nominal_p = if (nrow(row)) row$pval else NA_real_)
  }
}
enrichment <- do.call(rbind, enrich_rows)
enrichment$global_BH <- NA_real_
ok <- is.finite(enrichment$nominal_p)
enrichment$global_BH[ok] <- p.adjust(enrichment$nominal_p[ok], method = "BH")
enrichment$direction_correct <- with(enrichment,
  ifelse(expected_type == "reversal", ifelse(query_arm == "G3_up", NES < 0, NES > 0),
         ifelse(query_arm == "G3_up", NES > 0, NES < 0)))
write.table(enrichment, file.path(res_dir, "gate22_disease_query_enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

contrast_summary <- do.call(rbind, lapply(primary_ids, function(cid) {
  d <- enrichment[enrichment$contrast_id == cid, ]
  data.frame(contrast_id = cid, expected_type = expected_type[cid], evaluable = all(d$coverage_pass),
             both_directions_correct = all(d$direction_correct), both_nominal_p_lt_005 = all(d$nominal_p < 0.05),
             both_global_BH_lt_010 = all(d$global_BH < 0.10),
             contrast_pass = all(d$coverage_pass) && all(d$direction_correct) && all(d$nominal_p < 0.05) && all(d$global_BH < 0.10))
}))
write.table(contrast_summary, file.path(res_dir, "gate22_contrast_primary_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

line_specific_ids <- primary_ids[primary_ids != "GSE261434_pooled"]
core_rows <- list(); core_test_rows <- list()
for (cid in line_specific_ids) {
  dd <- de[de$contrast_id == cid, ]
  lfc <- setNames(dd$logFC, dd$gene_symbol)[core12]
  measured <- is.finite(lfc)
  stopifnot(sum(measured) >= 8L)
  expected_sign <- ifelse(expected_type[cid] == "reversal", -1, 1)
  wt <- suppressWarnings(wilcox.test(lfc[measured], mu = 0, alternative = ifelse(expected_sign < 0, "less", "greater"), exact = FALSE))
  core_rows[[length(core_rows) + 1L]] <- data.frame(contrast_id = cid, gene_symbol = core12,
                                                    logFC = as.numeric(lfc), expected_sign = expected_sign,
                                                    direction_correct = sign(lfc) == expected_sign)
  core_test_rows[[length(core_test_rows) + 1L]] <- data.frame(contrast_id = cid, expected_sign = expected_sign,
    measured_n = sum(measured), missing_genes = paste(core12[!measured], collapse = ";"),
    direction_correct_n = sum(sign(lfc[measured]) == expected_sign), median_logFC = median(lfc[measured]), p_one_sided = wt$p.value)
}
core_lfc <- do.call(rbind, core_rows)
core_tests <- do.call(rbind, core_test_rows)
core_tests$global_BH <- p.adjust(core_tests$p_one_sided, method = "BH")
core_tests$core12_pass <- core_tests$direction_correct_n >= 8 & core_tests$global_BH < 0.10
write.table(core_lfc, file.path(res_dir, "gate22_core12_gene_logfc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(core_tests, file.path(res_dir, "gate22_core12_direction_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

target_spec <- data.frame(contrast_id = c("GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1", "GSE289237_HMGA2"),
                          target = c("HIF1A", "EPAS1", "SIRT1", "HMGA2"), expected_sign = c(-1, -1, -1, 1))
target_qc <- do.call(rbind, lapply(seq_len(nrow(target_spec)), function(i) {
  s <- target_spec[i, ]; d <- de[de$contrast_id == s$contrast_id & de$gene_symbol == s$target, ]
  data.frame(s, measured = nrow(d) == 1L, logFC = if(nrow(d)) d$logFC else NA,
             p_value = if(nrow(d)) d$p_value else NA, BH = if(nrow(d)) d$BH else NA,
             direction_pass = nrow(d) == 1L && sign(d$logFC) == s$expected_sign)
}))
write.table(target_qc, file.path(res_dir, "gate22_target_manipulation_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

technical_plan <- list(
  GSE156565_HIF1A = c("HALLMARK_HYPOXIA"), GSE156565_EPAS1 = c("HALLMARK_HYPOXIA"),
  GSE261434_L2975 = c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"),
  GSE261434_SW1353 = c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"),
  GSE261434_pooled = c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")
)
technical_rows <- list()
for (cid in names(technical_plan)) {
  dd <- de[de$contrast_id == cid, ]; ranks <- sort(setNames(dd$moderated_t, dd$gene_symbol), decreasing = TRUE)
  sets <- hallmark[technical_plan[[cid]]]
  fg <- fgseaMultilevel(pathways = sets, stats = ranks, minSize = 20, maxSize = 500, eps = 0)
  technical_rows[[length(technical_rows) + 1L]] <- data.frame(contrast_id = cid, pathway = fg$pathway,
    measured_n = fg$size, NES = fg$NES, nominal_p = fg$pval)
}
technical <- do.call(rbind, technical_rows)
technical$global_BH <- p.adjust(technical$nominal_p, method = "BH")
technical$direction_correct <- technical$NES < 0
write.table(technical, file.path(res_dir, "gate22_technical_control_enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Pre-registered line-by-treatment heterogeneity: no preferred direction and no primary-gate role.
interaction_dd <- de[de$contrast_id == "GSE261434_interaction", ]
interaction_ranks <- sort(setNames(interaction_dd$moderated_t, interaction_dd$gene_symbol), decreasing = TRUE)
interaction_sets <- c(pathways, hallmark[c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")])
interaction_coverage <- vapply(interaction_sets, function(gs) sum(gs %in% names(interaction_ranks)), integer(1))
interaction_eligible <- interaction_coverage >= pmax(20L, ceiling(0.8 * lengths(interaction_sets)))
interaction_fg <- fgseaMultilevel(pathways=interaction_sets[interaction_eligible], stats=interaction_ranks,
                                  minSize=20, maxSize=500, eps=0)
interaction_enrichment <- do.call(rbind, lapply(names(interaction_sets), function(nm) {
  z <- interaction_fg[interaction_fg$pathway == nm, ]
  data.frame(feature_set=nm, frozen_n=length(interaction_sets[[nm]]), measured_n=interaction_coverage[nm],
             coverage_pass=interaction_eligible[nm], NES=if(nrow(z)) z$NES else NA_real_,
             nominal_p=if(nrow(z)) z$pval else NA_real_)
}))
interaction_enrichment$BH <- NA_real_
interaction_ok <- is.finite(interaction_enrichment$nominal_p)
interaction_enrichment$BH[interaction_ok] <- p.adjust(interaction_enrichment$nominal_p[interaction_ok], method="BH")
write.table(interaction_enrichment, file.path(res_dir,"gate22_enasidenib_line_interaction_enrichment.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
interaction_core <- setNames(interaction_dd$logFC,interaction_dd$gene_symbol)[core12]
interaction_core <- interaction_core[is.finite(interaction_core)]
interaction_core_p <- suppressWarnings(wilcox.test(interaction_core,mu=0,alternative="two.sided",exact=FALSE)$p.value)
write.table(data.frame(gene_symbol=names(interaction_core),interaction_logFC_SW1353_minus_L2975=as.numeric(interaction_core)),
            file.path(res_dir,"gate22_enasidenib_line_interaction_core12.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(measured_n=length(interaction_core),median_interaction_logFC=median(interaction_core),
                       wilcoxon_p_two_sided=interaction_core_p),
            file.path(res_dir,"gate22_enasidenib_line_interaction_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

hedges_g <- function(x0, x1) {
  n0 <- length(x0); n1 <- length(x1); df <- n0 + n1 - 2
  sp <- sqrt(((n0 - 1) * var(x0) + (n1 - 1) * var(x1)) / df)
  d <- (mean(x1) - mean(x0)) / sp; J <- 1 - 3 / (4 * df - 1); g <- J * d
  v <- (n0 + n1) / (n0 * n1) + g^2 / (2 * df)
  c(g = g, variance = v, ci_low = g - 1.96 * sqrt(v), ci_high = g + 1.96 * sqrt(v))
}
score_specs <- list(
  GSE156565_HIF1A = list(ds="GSE156565", control="siNC", treatment="siHIF1A", line=NA),
  GSE156565_EPAS1 = list(ds="GSE156565", control="siNC", treatment="siEPAS1", line=NA),
  GSE248490_SIRT1 = list(ds="GSE248490", control="shFirefly", treatment="shSIRT1", line=NA),
  GSE289237_HMGA2 = list(ds="GSE289237", control="scrambled_control", treatment="HMGA2_OE", line=NA),
  GSE261434_L2975 = list(ds="GSE261434", control="DMSO", treatment="enasidenib", line="L2975"),
  GSE261434_SW1353 = list(ds="GSE261434", control="DMSO", treatment="enasidenib", line="SW1353")
)
score_rows <- list(); effect_rows <- list()
for (cid in names(score_specs)) {
  sp <- score_specs[[cid]]; md <- sample_lock[sample_lock$dataset == sp$ds, ]; ex <- expr_by_dataset[[sp$ds]]
  if (!is.na(sp$line)) md <- md[md$cell_line == sp$line, ]
  ctrl <- md$sample_id[md$condition == sp$control]; trt <- md$sample_id[md$condition == sp$treatment]
  present <- intersect(core12, rownames(ex)); cmn <- rowMeans(ex[present, ctrl, drop = FALSE]); csd <- apply(ex[present, ctrl, drop = FALSE], 1, sd)
  present <- present[is.finite(csd) & csd > 0]; z <- sweep(ex[present, c(ctrl, trt), drop = FALSE], 1, cmn[present], "-")
  z <- sweep(z, 1, csd[present], "/"); score <- colMeans(z)
  hg <- hedges_g(score[ctrl], score[trt])
  score_rows[[length(score_rows) + 1L]] <- data.frame(contrast_id=cid, sample_id=c(ctrl,trt), role=c(rep("control",3),rep("treatment",3)), core12_score=score[c(ctrl,trt)])
  effect_rows[[length(effect_rows) + 1L]] <- data.frame(contrast_id=cid, n_control=length(ctrl), n_treatment=length(trt),
    hedges_g_treatment_minus_control=hg["g"], variance=hg["variance"], ci_low=hg["ci_low"], ci_high=hg["ci_high"], core_genes_scored=length(present))
}
score_table <- do.call(rbind, score_rows); effects <- do.call(rbind, effect_rows)
write.table(score_table, file.path(res_dir, "gate22_sample_core12_scores.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(effects, file.path(res_dir, "gate22_core12_hedges_g.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

axis_map <- c(GSE156565_HIF1A="HIF1A", GSE156565_EPAS1="EPAS1", GSE248490_SIRT1="SIRT1",
              GSE289237_HMGA2="HMGA2", GSE261434_L2975="enasidenib", GSE261434_SW1353="enasidenib")
axis_pass <- tapply(contrast_summary$contrast_pass[match(names(axis_map), contrast_summary$contrast_id)], axis_map, any)
panel_pass <- sum(axis_pass, na.rm = TRUE) >= 2
gate_status <- if (panel_pass) "COMPLETE_REAL_PERTURBATION_PANEL_SUPPORTED" else "COMPLETE_REAL_PERTURBATION_PANEL_NOT_SUPPORTED"
writeLines(gate_status, file.path(res_dir, "gate22_status.txt"))
summary_tab <- data.frame(item=c("gate_status","released_samples","all_replicate_groups_qc_pass","target_direction_pass_n_of_4",
                                  "primary_contrast_pass_n_of_7","independent_axis_pass_n_of_5","core12_contrast_pass_n_of_6","panel_pass"),
                          value=c(gate_status,nrow(sample_lock),all(replicate_qc$qc_pass),paste0(sum(target_qc$direction_pass),"/4"),
                                  paste0(sum(contrast_summary$contrast_pass),"/7"),paste0(sum(axis_pass),"/5"),paste0(sum(core_tests$core12_pass),"/6"),panel_pass))
write.table(summary_tab, file.path(res_dir, "gate22_gate_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# Published figure grammar only.
pretty <- c(GSE156565_HIF1A="siHIF1A", GSE156565_EPAS1="siEPAS1", GSE248490_SIRT1="shSIRT1",
            GSE289237_HMGA2="HMGA2-OE", GSE261434_L2975="Enasidenib L2975",
            GSE261434_SW1353="Enasidenib SW1353", GSE261434_pooled="Enasidenib pooled")
save_pair <- function(p, stem, width_mm, height_mm) {
  ggsave(file.path(fig_dir, paste0(stem,".pdf")), p, width=width_mm, height=height_mm, units="mm", device=cairo_pdf)
  grDevices::png(file.path(fig_dir, paste0(stem,".png")), width=width_mm/25.4*300, height=height_mm/25.4*300, units="px", res=300, type="cairo")
  print(p); grDevices::dev.off()
}

hdat <- core_lfc; hdat$contrast <- factor(pretty[hdat$contrast_id], levels=pretty[line_specific_ids]); hdat$gene_symbol <- factor(hdat$gene_symbol, levels=rev(core12))
p1 <- ggplot(hdat, aes(contrast, gene_symbol, fill=pmax(pmin(logFC,2),-2))) + geom_tile(color="#FFFFFF",linewidth=.2) +
  scale_fill_gradient2(low="#2C7FB8",mid="#F7F7F7",high="#D6604D",midpoint=0,limits=c(-2,2),na.value="#FFFFFF",name="log2FC") +
  labs(x=NULL,y=NULL)+theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=35,hjust=1),axis.line=element_blank(),axis.ticks=element_blank())
save_pair(p1,"G22_F01_core12_logfc_heatmap",170,105)

edat <- enrichment; edat$contrast <- factor(pretty[edat$contrast_id], levels=pretty[primary_ids]); edat$query_arm <- factor(edat$query_arm, levels=c("G3_down","G3_up")); edat$size_plot <- pmin(-log10(pmax(edat$global_BH,1e-12)),12)
p2 <- ggplot(edat, aes(contrast,query_arm)) +
  geom_point(data=edat[is.finite(edat$NES),],aes(color=NES,size=size_plot),alpha=.9) +
  geom_point(data=edat[!is.finite(edat$NES),],shape=4,size=2.5,stroke=.65,color="#808080") +
  scale_color_gradient2(low="#2C0A7A",mid="#3FAE54",high="#FFD92F",midpoint=0,name="NES") + scale_size(range=c(2,8),name="-log10 global BH") +
  guides(color=guide_colorbar(barheight=grid::unit(25,"mm"))) +
  labs(x=NULL,y=NULL)+theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=35,hjust=1),plot.margin=margin(8,8,8,8))
save_pair(p2,"G22_F02_disease_query_bubble",170,92)

tdat <- technical; tdat$contrast <- factor(pretty[tdat$contrast_id], levels=pretty[names(technical_plan)]); tdat$size_plot <- pmin(-log10(pmax(tdat$global_BH,1e-12)),12)
p3 <- ggplot(tdat,aes(contrast,pathway,color=NES,size=size_plot))+geom_point(alpha=.9)+
  scale_color_gradient2(low="#67A9CF",mid="#B8B8B8",high="#D6604D",midpoint=0,name="NES")+scale_size(range=c(2,8),name="-log10 global BH")+
  guides(color=guide_colorbar(barheight=grid::unit(25,"mm")))+
  labs(x=NULL,y=NULL)+theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=35,hjust=1),plot.margin=margin(10,8,8,8))
save_pair(p3,"G22_F03_technical_control_bubble",170,82)

fdat <- effects; fdat$label <- factor(pretty[fdat$contrast_id], levels=rev(pretty[line_specific_ids]))
p4 <- ggplot(fdat,aes(hedges_g_treatment_minus_control,label))+geom_vline(xintercept=0,linetype=2,color="#808080",linewidth=.35)+
  geom_errorbarh(aes(xmin=ci_low,xmax=ci_high),height=0,color="#231F20",linewidth=.5)+geom_point(shape=15,size=3,color="#34349A")+
  labs(x="Hedges g (treatment minus control)",y=NULL)+theme_classic(base_size=8)
save_pair(p4,"G22_F04_core12_effect_forest",105,125)

realbars <- target_qc[,c("contrast_id","target","logFC")]; realbars$label <- paste0(realbars$target," real perturbation"); realbars$effect <- realbars$logFC; realbars$evidence <- "Real target log2FC"
virt <- read.delim(file.path(root,"results/gate10/gate10_primary_direction_summary.tsv"),check.names=FALSE)
virt$label <- paste(virt$candidate,virt$direction,"CellOracle"); virt$effect <- virt$median_patient_core_delta; virt$evidence <- "Frozen virtual median core delta"
bdat <- rbind(realbars[,c("label","effect","evidence")],virt[,c("label","effect","evidence")]); bdat$label <- factor(bdat$label,levels=rev(bdat$label))
p5 <- ggplot(bdat,aes(effect,label))+geom_vline(xintercept=0,color="#808080",linewidth=.35)+geom_col(fill="#CC6C6C",width=.68)+
  facet_wrap(~evidence,ncol=1,scales="free")+labs(x="Native effect scale",y=NULL)+theme_classic(base_size=8)+theme(strip.background=element_blank(),strip.text=element_text(face="bold"),plot.margin=margin(8,8,8,8))
save_pair(p5,"G22_F05_real_virtual_direction_bars",170,92)

figure_source <- data.frame(figure_id=sprintf("G22_F%02d",1:5),
 file_stem=c("G22_F01_core12_logfc_heatmap","G22_F02_disease_query_bubble","G22_F03_technical_control_bubble","G22_F04_core12_effect_forest","G22_F05_real_virtual_direction_bars"),
 source_table=c("gate22_core12_gene_logfc.tsv","gate22_disease_query_enrichment.tsv","gate22_technical_control_enrichment.tsv","gate22_core12_hedges_g.tsv","gate22_target_manipulation_qc.tsv + Gate10 frozen table"),
 published_prototype=c("Xu 2026 Fig.5A","Xu 2026 Fig.1C","Xu 2026 Fig.3C-F","Wang 2026 Fig.2I / Cochrane","Xu 2026 Fig.5B"),
 width_mm=c(170,170,170,105,170),height_mm=c(105,92,82,125,92))
manifest_rows <- list()
for(i in seq_len(nrow(figure_source))) for(ext in c("pdf","png")) {
  f <- file.path(fig_dir,paste0(figure_source$file_stem[i],".",ext))
  manifest_rows[[length(manifest_rows)+1L]] <- data.frame(figure_source[i,],format=ext,bytes=file.info(f)$size,sha256=digest(file=f,algo="sha256"),status="GENERATED_BY_FROZEN_PUBLISHED_CONTRACT")
}
write.table(do.call(rbind,manifest_rows),file.path(res_dir,"gate22_figure_provenance_manifest.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

fingerprints <- do.call(rbind,lapply(inputs,function(f)data.frame(file=f,bytes=file.info(file.path(root,f))$size,sha256=digest(file=file.path(root,f),algo="sha256"))))
write.table(fingerprints,file.path(res_dir,"gate22_analysis_input_fingerprints.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(toJSON(list(R=R.version.string,packages=list(edgeR=as.character(packageVersion("edgeR")),limma=as.character(packageVersion("limma")),fgsea=as.character(packageVersion("fgsea")),ggplot2=as.character(packageVersion("ggplot2"))),seed=220261434),pretty=TRUE,auto_unbox=TRUE),file.path(res_dir,"gate22_analysis_environment.json"))
cat(gate_status,"\n")
